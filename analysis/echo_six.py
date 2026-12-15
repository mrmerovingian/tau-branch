"""Six Stripe 82 targets. Mandal et al., ApJ 968, 59, table 3b/c, CC BY 4.0."""
import csv
from hashlib import sha256
from io import BytesIO
from math import erfc, exp, lgamma, log, sqrt
from pathlib import Path
import sys
import tarfile

import numpy as np


DATA=Path(__file__).resolve().parents[1]/'data'
SOURCE='https://content.cld.iop.org/journals/0004-637X/968/2/59/revision1/apjad414dt3_mrt.tar.gz'
CHECK='199506e5a9016d76112ac98b71950701e52833427f5d0812828e38cd15cc75f1'
IDS=('2578827','1561676','1716222','36047','1413956','1666630')
MODES=('raw','adc','adc_rawerr','raw_adcerr','max','guard')
TRIALS=2*(7384+142)
DRAWS=4096
DELAYS=(0,30,90,180,365,540,730,900)


def save(suffix,rows):
    with (DATA/('echo-six'+suffix+'.csv')).open('w',encoding='ascii',newline='') as f:
        writer=csv.DictWriter(f,rows[0].keys(),lineterminator='\n')
        writer.writeheader()
        for row in rows:
            writer.writerow({k:format(v,'.12g') if isinstance(v,(float,np.floating)) else v
                             for k,v in row.items()})


def extract(path):
    if path=='--fetch':
        from urllib.request import urlopen
        with urlopen(SOURCE,timeout=90) as f:
            payload=f.read()
    else:
        payload=Path(path).read_bytes()
    assert sha256(payload).hexdigest()==CHECK
    signals={}
    with tarfile.open(fileobj=BytesIO(payload),mode='r:gz') as archive:
        for label,letter,skip in [('raw','b',16),('adc','c',17)]:
            rows=archive.extractfile('datafile3'+letter+'.txt').read().decode('ascii').splitlines()
            for line in rows[skip:]:
                name,t,x,err,b=line.split()
                if name in IDS:
                    item=signals.setdefault((name,b[:2],t),dict(id=name,band=b[:2],mjd=t))
                    assert label not in item
                    item[label],item[label+'_err']=x,err
    result=[]
    for name in IDS:
        a,b=([signals[k] for k in sorted(signals) if k[:2]==(name,band)] for band in ('W1','W2'))
        pairs=[(x,y) for x in a for y in b if abs(float(x['mjd'])-float(y['mjd']))<=2]
        for j,(x,y) in enumerate(pairs,1):
            assert 'visit' not in x and 'visit' not in y
            x['visit']=y['visit']=j
        for r in a+b:
            r.setdefault('visit',0)
            assert 'raw' in r and 'adc' in r
            result.append(r)
    save('-flux',result)


def matched(allrows,name):
    rows=sorted((r for r in allrows if r['id']==name and int(r['visit'])),
                key=lambda r:(r['band'],int(r['visit'])))
    return {field:np.array([float(r[field]) for r in rows]).reshape(2,-1)
            for field in ('mjd','raw','raw_err','adc','adc_err')}


def rates(key,rows):
    # All entries, including times with no counterpart in the other band.
    # Feasibility of an L-Lipschitz interpolant is equivalent to every
    # lower endpoint being below every upper endpoint plus L*distance.
    for mode in ('raw','adc'):
        for k in (1,2,3):
            bands=[]
            for band in ('W1','W2'):
                t,x,e=np.array([(round(1e6*float(r['mjd'])),float(r[mode]),k*float(r[mode+'_err']))
                                for r in rows if r['id']==key and r['band']==band]).T
                bands.append((t,x-e,x+e))
            (t,x0,x1),(u,y0,y1)=bands
            for width in (0,1,7):
                def own(times,lo,hi):
                    i,j=np.where(~np.eye(len(times),dtype=bool))
                    return max(0.,np.max((lo[i]-hi[j])/(abs(times[i]-times[j])/1e6+2*width)))
                sx,sy=own(*bands[0]),own(*bands[1])
                gap=abs(t[:,None]-u)/1e6+2*width
                coef=x0[None,:]-x1[:,None]
                def feasible(v):
                    if v<sy:
                        return False
                    low=(y0-v*gap).max(axis=1)
                    high=(y1+v*gap).min(axis=1)
                    rhs=high[None,:]-low[:,None]
                    bound=rhs/np.where(coef==0,1,coef)
                    a=max(0.,bound[coef<0].max(initial=0.))
                    b=min(v/sx if sx else np.inf,bound[coef>0].min(initial=np.inf))
                    return b>0 and b>=a and not np.any(rhs[coef==0]<0)
                lo,hi=0.,100.
                assert feasible(hi)
                for _ in range(64):
                    mid=(lo+hi)/2
                    if feasible(mid):
                        hi=mid
                    else:
                        lo=mid
                yield dict(id=key,mode=mode,k=k,width=width,rate=hi if hi>=1e-12 else 0.)


def tail(x,n):
    # Survival function for integer chi-square degrees of freedom.
    if x<=0:
        return 1.
    u=x/2
    p=erfc(sqrt(u)) if n%2 else exp(-u)
    for k in range(1 if n%2 else 2,n,2):
        p+=exp((k/2)*log(u)-u-lgamma(1+k/2))
    return p


def critical(n,p):
    low,high=0.,200.
    for _ in range(64):
        z=(low+high)/2
        if tail(z,n)>p:
            low=z
        else:
            high=z
    return high


def variance(t,sx,sy,guard):
    return ((t*sx+(1-t)*sy)**2 if guard else (t*sx)**2+((1-t)*sy)**2)


CELLS=16384


def lower(x,y,sx,sy,guard,cells):
    # Write y-b*x up to scale as y-t*(x+y), t=b/(1+b). Replace
    # each convex variance by its maximum in the closed cell. The
    # resulting quadratic has an analytic constrained minimizer.
    t=np.arange(cells+1)[:,None]/cells
    v=variance(t,sx,sy,guard)
    w=1/np.maximum(v[1:],v[:-1]).T
    norm=w.sum(axis=0)
    x=x-x[:,:1]
    y=y-y[:,:1]
    z=x+y
    my=y@w
    mz=z@w
    u=(y*y)@w-my*my/norm
    q=(z*z)@w-mz*mz/norm
    r=(z*y)@w-mz*my/norm
    tilt=np.clip(r/np.maximum(q,1e-30),t[:-1,0],t[1:,0])
    value=u+tilt*(tilt*q-2*r)
    i=np.arange(len(x))
    j=value.argmin(axis=1)
    return value[i,j],tilt[i,j]


def evaluate(x,y,sx,sy,t,guard):
    w=1/variance(t[:,None],sx,sy,guard)
    delta=y-t[:,None]*(x+y)
    center=np.sum(w*delta,axis=1)/w.sum(axis=1)
    return np.sum(w*(delta-center[:,None])**2,axis=1),center


def bound(x,y,sx,sy,guard=False):
    xx,yy=x[None],y[None]
    lo,t=lower(xx,yy,sx,sy,guard,CELLS)
    upper,center=evaluate(xx,yy,sx,sy,t,guard)
    assert lo[0]<=upper[0]+1e-9 and t[0]<1
    return float(lo[0]),float(upper[0]),float(t[0]/(1-t[0])),float(center[0]/(1-t[0]))


def box(x,y,sx,sy):
    # Intersection of the projected rectangles is equivalent to pairwise
    # overlap. Each constraint at fixed k is linear in t.
    dx,dy=np.subtract.outer(x,x),np.subtract.outer(y,y)
    ex,ey=np.add.outer(sx,sx),np.add.outer(sy,sy)
    lo,hi=0.,1000.
    for _ in range(60):
        k=(lo+hi)/2
        a=dy-k*ey
        b=-dx-k*ex-a
        r=-a/np.where(b==0,1,b)
        low=np.max(r[b<0],initial=0.)
        high=np.min(r[b>0],initial=1.)
        if low<=high and not np.any((b==0)&(a>0)):
            hi=k
        else:
            lo=k
    return hi


def observed(key,d,mode):
    f='raw' if mode in ('raw','raw_adcerr') else 'adc'
    e='raw_err' if mode in ('raw','adc_rawerr') else 'adc_err'
    x,y=d[f]
    sx,sy=(np.maximum(d['raw_err'],d['adc_err']) if mode in ('max','guard') else d[e])
    guard=mode=='guard'
    n=len(x)
    q0,q,b,a=bound(x,y,sx,sy,guard)
    p=tail(q0,n-1)
    removed=[bound(*(np.delete(w,j) for w in (x,y,sx,sy)),guard)[0] for j in range(n)]
    return dict(id=key,mode=mode,n=n,lag_max=round(float(np.max(abs(d['mjd'][1]-d['mjd'][0]))),6),
                slope=b,offset=a,q=q,q_lo=q0,p=p,p_all=min(1.,TRIALS*p),
                loo=tail(min(removed),n-2),skip=1+int(np.argmin(removed)),
                critical=critical(n-1,.05/TRIALS),kbox=box(x,y,sx,sy))


def reject(x,y,sx,sy,cut):
    # Nested partitions: only refine if the coarse bounds straddle cut.
    result=np.zeros(len(x),bool)
    active=np.arange(len(x))
    for cells in (16,64,256,1024,4096,CELLS):
        if not len(active):
            break
        lo,t=lower(x[active],y[active],sx,sy,False,cells)
        result[active[lo>=cut]]=True
        if cells==CELLS:
            break
        upper,_=evaluate(x[active],y[active],sx,sy,t,False)
        active=active[(lo<cut)&(upper>=cut)]
    return result.mean()


def simulate(key,d,seed):
    dates=d['mjd']
    n=len(dates[0])
    sx,sy=.10*np.median(d['raw'],axis=1)
    rng=np.random.Generator(np.random.PCG64(seed))
    z=rng.standard_normal((DRAWS,2*n))
    e1,e2=rng.standard_normal((2,DRAWS,n))
    local=critical(n-1,.05)
    full=critical(n-1,.05/TRIALS)
    sync={}
    # Exponential smoothing of the common OU. Use the same normal
    # innovations and physical variability amplitudes across noise models.
    for delay in DELAYS:
        u=np.r_[dates[0],dates[1]-delay]
        t=np.abs(np.subtract.outer(u,u))
        cov=(300*np.exp(-t/300)-60*np.exp(-t/60))/240
        vals,vec=np.linalg.eigh(cov)
        assert vals.min()>-1e-10
        # Symmetric root, including exactly coincident sampling dates.
        f=z@((vec*np.sqrt(np.maximum(vals,0)))@vec.T)
        for mode in ('raw','adc'):
            a,b=d[mode+'_err']
            x=sx*f[:,:n]+a*e1
            y=sy*f[:,n:]+b*e2
            if delay==0:
                sync[mode]=reject(x,sy*f[:,:n]+b*e2,a,b,local)
            yield dict(id=key,mode=mode,delay=delay,detect=reject(x,y,a,b,full),
                       draws=DRAWS,local=reject(x,y,a,b,local),sync=sync[mode])


def main():
    if len(sys.argv)>1:
        extract(sys.argv[1])
    with (DATA/'echo-six-flux.csv').open(encoding='ascii') as src:
        allrows=list(csv.DictReader(src))
    summary=[]
    trials=[]
    for j,key in enumerate(IDS):
        d=matched(allrows,key)
        summary.extend(observed(key,d,mode) for mode in MODES)
        trials.extend(simulate(key,d,41000+j))
        print(key,len(d['raw'][0]),flush=True)
    save('',summary)
    save('-power',trials)
    save('-rate',[r for key in IDS for r in rates(key,allrows)])


if __name__=='__main__':
    main()
