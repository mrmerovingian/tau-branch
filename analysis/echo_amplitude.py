"""Sharp driver oscillations on fixed J0209 dust maps, with primal and dual certificates."""
from collections import defaultdict
from csv import DictWriter
from fractions import Fraction
from math import cos, fsum, radians

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, linprog, milp

from dust_radii import DATA, heat, radius, records

ID = '1716222'
MAPKEY = ('origin','mode','mix','step','n','angle')
SAMPLE = [r for r in records('echo-six-flux') if r['id']==ID]
SOURCE = {r['origin']:r for r in records('dust-radii-source')}
NORM = next(r for r in records('dust-radii') if r['id']==ID)


def maps():
    groups = defaultdict(list)
    for name in ('patches','sectors'):
        for row in records('dust-radii-'+name):
            groups[tuple(row.get(k,'0') for k in MAPKEY)].append(row)
    return groups


def kernel(key,patches,levels=None):
    origin,_,_,_,n,angle = key
    width = cos(radians(float(angle)))
    start = .5*(1-width)
    z = float(NORM['z'])
    L = 10**float(SOURCE[origin]['logL'])
    sector = []
    shift = np.zeros(2)
    peak = 0.
    for p in patches:
        i,T,b = (int(p[k]) for k in ('i','T','beta'))
        p1,u,p2,v = heat(z,T,b)
        if levels is not None:
            lower,upper = levels
            def value(q):
                return q*np.array(heat(z,T*q**(1/(4+b)),b)[::2])
            u,v = value(upper)-value(lower)
            shift += (value(lower)-np.array([p1,p2]))*float(p['share'])*width/int(n)
            peak = max(peak,T*upper**(1/(4+b)))
        light = 2*(1+z)*radius(L,T,b)
        sector.append(((start+width*i/int(n))*light,(start+width*(i+1)/int(n))*light,
                       np.array([u,v])*float(p['share'])/light))
    bands = np.array([int(r['band'][1])-1 for r in SAMPLE])
    times = np.array([float(r['mjd']) for r in SAMPLE])
    limits = np.unique([times-end for a,b,_ in sector for end in (a,b)])
    mat = np.zeros((len(times),len(limits)-1))
    for left,right,g in sector:
        lo = np.searchsorted(limits,times-right)
        hi = np.searchsorted(limits,times-left)
        for i,(l,r) in enumerate(zip(lo,hi)):
            mat[i,l:r] += g[bands[i]]
    mat *= np.diff(limits)
    X = np.array([float(NORM['x'+i])/float(SOURCE[origin]['relative']) for i in '12'])
    baseline = np.array([float(NORM['m'+i]) for i in '12'])[bands]
    if levels is not None:
        factor = baseline/X[bands]
        return limits,baseline+shift[bands]*factor,mat*factor[:,None],peak
    norm = mat.sum(axis=1)
    gain = np.array([np.mean(norm[bands==j])/X[j] for j in range(2)])
    assert np.max(np.abs(norm/X[bands]-gain[bands]))<1e-10
    K = mat/norm[:,None]
    y = (np.array([float(r['adc']) for r in SAMPLE])/baseline-1)/gain[bands]
    e = np.array([float(r['adc_err']) for r in SAMPLE])/baseline/gain[bands]
    return limits,K,bands,gain,y,e


def pair_bound(K,bands,lo,hi):
    return max(((low-high)/(.5*np.abs(K[i]-K[j]).sum()),i,j)
               for i,low in enumerate(lo) for j,high in enumerate(hi)
               if bands[i]==bands[j] and low>high)


def solve(K,bands,lo,hi,anchored,floor=0.):
    # Variables are reciprocal amplitude, intercept(s) / amplitude, and values in [0,1].
    n,cols = K.shape
    if anchored:
        lo,hi = lo+1-floor,hi+1-floor
        B = np.ones((n,1))
        base = [(0,None)]
    else:
        B = np.eye(2)[bands]
        base = [(None,None)]*2
    mat = np.empty((2*n,1+len(base)+cols))
    mat[:n,0],mat[n:,0] = lo,-hi
    mat[:n,1:1+len(base)] = -B
    mat[:n,1+len(base):] = -K
    mat[n:,1:] = -mat[:n,1:]
    cost = np.zeros(mat.shape[1])
    cost[0] = -1.
    res = linprog(cost,A_ub=100*mat,b_ub=np.zeros(2*n),
                  bounds=[(0,None)]+base+[(0,1)]*cols,method='highs-ds',
                  options={'primal_feasibility_tolerance':1e-9,'dual_feasibility_tolerance':1e-9})
    assert res.success, res.message
    dual = res.ineqlin.marginals
    y = dual[n:]-dual[:n]
    y /= np.max(np.abs(y))
    for col in B.T:
        ix = np.flatnonzero(col)
        if not anchored or fsum(y[ix])>0:
            y[ix[-1]] = -fsum(y[ix[:-1]])
    top = lambda: float(np.where(y>=0,y*lo,y*hi).sum())
    if res.x[0]<1.e-11:
        # Cone separation for nonnegative L. Repair roundoff by a uniform negative shift.
        assert anchored
        mass = K.sum(axis=0)
        keep = mass>0
        y -= max(0.,float(((y@K)[keep]/mass[keep]).max()))+1.e-9
        assert (y@K).max()<=0 and top()>1.e-8
        return None,None,y,None
    denominator = float(np.maximum(y@K,0).sum())
    lower = top()/denominator
    amp = 1/res.x[0]
    offset = res.x[1:1+len(base)]*amp
    x = np.clip(res.x[-cols:],0,1)
    x[x<1e-11] = 0
    x[x>1-1e-11] = 1
    pred = K@x*amp+B@offset
    assert np.max(np.maximum(lo-pred,pred-hi))<1.e-7
    assert abs(lower-amp)<2.e-6*max(1,amp),(lower,amp)
    return amp,offset,y,x


def binary(key,patches,levels,k):
    # A single binary source on a coarser grid. Integrate every actual overlap.
    edges,base,K,peak = kernel(key,patches,levels)
    target = np.array([float(r['adc']) for r in SAMPLE])
    sigma = np.array([float(r['adc_err']) for r in SAMPLE])
    step = 3 if k==1 else 500
    t = np.arange(np.floor(edges[0]),edges[-1]+step,step)
    integrated = np.array([np.interp(t,edges,np.r_[0,row.cumsum()]) for row in K])
    mat = np.diff(integrated,axis=1)/sigma[:,None]
    targets = (target-base)/sigma
    eps = k-.002
    res = milp(np.zeros(mat.shape[1]),integrality=1,bounds=Bounds(0,1),
               constraints=LinearConstraint(mat,targets-eps,targets+eps))
    assert res.success,res.message
    x = np.rint(res.x)
    err = mat@x-targets
    assert max(abs(err))<k
    keep = np.r_[True,np.diff(x)!=0]
    return peak,t[:-1][keep],np.where(x[keep]>0,levels[1],levels[0]),target+err*sigma,err,t[-1]


def optical(times,q,k):
    # Count simultaneous interval hits, once on this path and once allowing either
    # brightness on each optical date. No interpolation and no survey correction.
    opt = [r for r in records('echo-optical') if r['id']==ID and r['survey'].endswith('-g')]
    assert len(opt)==68
    levels = [Fraction(str(min(q))),Fraction(str(max(q)))]
    fixed = q[np.searchsorted(times,[float(r['mjd']) for r in opt],side='right')-1]
    # Exact inclusive endpoints matter when two published intervals just touch.
    def miss(values):
        intervals = []
        for r,choices in zip(opt,values):
            f,d = Fraction(r['flux']),k*Fraction(r['err'])
            intervals.append([((f-d)/v,(f+d)/v) for v in choices])
        n,a = min((sum(not any(lo<=s<=hi for lo,hi in bounds) for bounds in intervals),s)
                  for candidates in intervals for s,_ in candidates)
        return n,float(a)
    return miss([[Fraction(str(v))] for v in fixed]),miss([levels]*len(opt))


def thermal():
    choices = {('10',1):(.87,1.13),('10',2):(1.015,1.047),
               ('30',1):(.76,1.17),('30',2):(1.02,1.07)}
    sample,light,flux = [],[],[]
    for row in records('echo-amplitude'):
        angle,k = row['angle'],int(row['k'])
        if row['mode']!='jav' or (angle,k) not in choices:
            continue
        key = tuple(row[c] for c in MAPKEY)
        low,high = choices[angle,k]
        peak,t,q,pred,err,end = binary(key,maps()[key],(low,high),k)
        durations = np.diff(np.r_[t,end])
        idx = row['case']
        op = [float(r['mjd']) for r in records('echo-optical') if r['id']==ID
              and r['survey'].endswith('-g')]
        assert t[0]<=min(op)<=max(op)<end
        (fixed,coef),(relaxed,coef2) = optical(t,q,k)
        print(idx,k,(low,high),peak,max(abs(err)),len(t)-1,min(durations),
              np.median(durations),fixed,relaxed,flush=True)
        sample.append(dict(case=idx,angle=angle,k=k,low=low,high=high,amplitude=high-low,
                           tmax=peak,worst=max(abs(err)),changes=len(t)-1,
                           shortest=min(durations),median=np.median(durations),
                           missed=fixed,scale=coef,unassigned=relaxed,scale2=coef2))
        for start,length,level in zip(t,durations,q):
            light.append(dict(case=idx,start=start,end=start+length,level=level))
        for i,(r,value,s) in enumerate(zip(SAMPLE,pred,err)):
            flux.append(dict(case=idx,i=i,band=r['band'],mjd=r['mjd'],adc=r['adc'],
                             adc_err=r['adc_err'],fit=value,residual=s))
    save('-thermal',sample)
    save('-thermal-path',light)
    save('-flux',flux)
    optical_counts()


def optical_counts():
    # Control test: two arbitrary common optical levels, irrespective of the IR fit.
    rows = []
    for group in ('g','SDSS-g','PS1-g','DES-g'):
        obs = [r for r in records('echo-optical') if r['id']==ID and r['survey'].endswith(group)]
        for k in (1,2):
            intervals = [(Fraction(r['flux'])-k*Fraction(r['err']),
                          Fraction(r['flux'])+k*Fraction(r['err'])) for r in obs]
            masks = {x:sum(1<<i for i,(a,b) in enumerate(intervals) if a<=x<=b)
                     for x,_ in intervals}
            miss,u,v = min((len(obs)-(m|n).bit_count(),a,b)
                           for a,m in masks.items() for b,n in masks.items() if b>=a)
            levels = []
            for lo,hi in sorted(intervals,key=lambda rng:rng[1]):
                if not levels or levels[-1]<lo:
                    levels.append(hi)
            rows.append(dict(group=group,n=len(obs),k=k,missed=miss,first=float(u),second=float(v),
                             required=len(levels)))
    save('-optical',rows)


def certificate(tag,offset,dual,x,limits,proof,paths):
    proof.append(dict(**tag,base1=None if offset is None else offset[0],
                      base2=offset[1] if tag['model']=='free' else None,
                      **{'y'+str(i):v for i,v in enumerate(dual)}))
    if x is not None:
        for pos in np.flatnonzero(np.r_[True,np.diff(x)!=0]):
            v = float(x[pos])
            paths.append(dict(**tag,mjd=limits[pos],level=int(v) if v in (0,1) else v))


def positive():
    rows,proof,paths = [],[],[]
    groups = maps()
    for row in records('echo-amplitude'):
        key = tuple(row[c] for c in MAPKEY)
        patches = groups[key]
        coeff = [heat(float(NORM['z']),int(p['T']),int(p['beta'])) for p in patches]
        floor = max(0.,max(1-min(a/b,c/d) for a,b,c,d in coeff))
        amin,amp = float(row['amin']),float(row['anchored'])
        reuse = amin>=floor
        if not reuse:
            limits,K,bands,gain,y,e = kernel(key,patches)
            k = int(row['k'])
            amp,offset,dual,x = solve(K,bands,y-k*e,y+k*e,True,floor)
            amin = floor+offset[0] if amp is not None else None
            certificate(dict(case=row['case'],model='positive'),offset,dual,x,limits,proof,paths)
        rows.append(dict(case=row['case'],floor=floor,reuse=int(reuse),feasible=int(amp is not None),
                         amplitude=amp,amin=amin,amax=None if amp is None else amin+amp))
    save('-positive',rows)
    save('-positive-proof',proof)
    save('-positive-path',paths)


def save(suffix,rows):
    with (DATA/('echo-amplitude'+suffix+'.csv')).open('w',encoding='utf-8',newline='') as stream:
        writer = DictWriter(stream,fieldnames=rows[0].keys(),lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)
    print(suffix or 'maps',len(rows))


def main():
    sample,proof,paths = [],[],[]
    for key,patches in maps().items():
        limits,K,bands,gain,y,e = kernel(key,patches)
        for k in (0,1,2):
            lo,hi = y-k*e,y+k*e
            pair,i,j = pair_bound(K,bands,lo,hi)
            row = dict(case=len(sample),**dict(zip(MAPKEY,key)),k=k,g1=gain[0],g2=gain[1],
                       pair=pair,pair_i=i,pair_j=j)
            for model in ('free','anchored'):
                tag = dict(case=row['case'],model=model)
                amp,offset,dual,x = solve(K,bands,lo,hi,model=='anchored')
                row[model] = amp
                certificate(tag,offset,dual,x,limits,proof,paths)
                if model=='anchored':
                    row.update(amin=None if amp is None else offset[0],
                               amax=None if amp is None else offset[0]+amp)
            sample.append(row)
    save('',sample)
    save('-proof',proof)
    save('-path',paths)
    positive()
    thermal()


if __name__=='__main__':
    main()
