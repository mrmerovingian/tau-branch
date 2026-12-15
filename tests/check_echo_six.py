"""Independent checks of the six flux comparisons. Requires NumPy."""
import csv
import math
from fractions import Fraction
from pathlib import Path
import sys
import tarfile

import numpy as np


ROOT=Path(__file__).resolve().parents[1]/'data'
IDS=['2578827','1561676','1716222','36047','1413956','1666630']
MODES=['raw','adc','adc_rawerr','raw_adcerr','max','guard']


def rows(suffix):
    with (ROOT/f'echo-six{suffix}.csv').open(encoding='ascii') as f:
        return list(csv.DictReader(f))


def equal(a,b):
    assert math.isclose(float(a),float(b),rel_tol=2e-8,abs_tol=2e-15), (a,b)


def source(file,data):
    with tarfile.open(file,'r:gz') as f:
        for mode,label in [('raw','b'),('adc','c')]:
            got={}
            for line in f.extractfile('datafile3'+label+'.txt'):
                parts=line.decode('ascii').split()
                if parts and parts[0] in IDS:
                    got[(parts[0],parts[-1][:2],parts[1])]=tuple(parts[2:4])
            assert got=={(r['id'],r['band'],r['mjd']):(r[mode],r[mode+'_err']) for r in data}


def tail(q,df):
    # Upper incomplete gamma: lower series or upper continued fraction.
    u=q/2
    a=df/2
    factor=math.exp(a*math.log(u)-u-math.lgamma(a))
    if u<a+1:
        s=term=1/a
        for j in range(1,100):
            term*=u/(a+j)
            s+=term
        return 1-factor*s
    r=0.
    for j in range(160,0,-1):
        r=j*(a-j)/(u+2*j+1-a+r)
    return factor/(u+1-a+r)


def verify_lines(z):
    # Test feasibility using the integer inequality d*b <= f for b>0.
    lo,hi=Fraction(0),None
    for d,f in z:
        if d==0:
            if f<0:
                return False
        elif d>0:
            if hi is None or f*hi.denominator<d*hi.numerator:
                hi=Fraction(f,d)
        elif f*lo.denominator<d*lo.numerator:
            lo=Fraction(f,d)
        if hi is not None and (hi<=0 or lo>hi):
            return False
    return True


def boxes(x,y,sx,sy,k):
    intervals=[]
    for a,b,c,d in zip(x,y,sx,sy):
        a,b,c,d=[round(float(v)*10000) for v in (a,b,c,d)]
        intervals.append((a*k.denominator-c*k.numerator,a*k.denominator+c*k.numerator,
                          b*k.denominator-d*k.numerator,b*k.denominator+d*k.numerator))
    return verify_lines((p[0]-q[1],p[3]-q[2]) for p in intervals for q in intervals)


def possible_rate(items,mode,k,width,v):
    # Construct slope constraints from all four types of ordered pairs
    # of lower and upper endpoints. All comparisons are rational.
    a,b=[],[]
    for r in items:
        t=int(Fraction(r['mjd'])*10**6)
        x=int(Fraction(r[mode])*10000)
        e=k*int(Fraction(r[mode+'_err'])*10000)
        (a if r['band']=='W1' else b).append((t,x-e,x+e))
    def reach(p,q):
        return (abs(p[0]-q[0])+2*width*10**6)*v.numerator
    h=v.denominator*100
    if any((p[1]-q[2])*h>reach(p,q) for p in b for q in b):
        return False
    def constraints():
        for p in a:
            for q in a:
                yield (p[1]-q[2])*h,reach(p,q)
                # A lower bound on the intercept from q and any W2 point
                # must fit under every upper bound from p and a W2 point.
                high=min(s[2]*h+reach(p,s) for s in b)
                low=max(s[1]*h-reach(q,s) for s in b)
                yield (p[1]-q[2])*h,high-low
    return verify_lines(constraints())


def minima(x,y,sx,sy,guard):
    # Center with all weights, then delete single points analytically by
    # the weighted rank-one update, simultaneously in all 16384 cells.
    edges=np.linspace(0,1,16385)[:,None]
    a=edges*sx
    b=(1-edges)*sy
    w=1/((a+b)**2 if guard else a*a+b*b)
    w=np.minimum(w[:-1],w[1:])
    total=w.sum(axis=1,keepdims=True)
    p=y-w@y[:,None]/total
    r=x+y-w@(x+y)[:,None]/total
    def series(values):
        s=(values*w).sum(axis=1,keepdims=True)
        return np.hstack([s,s-values*w*total/(total-w)])
    m=series(p*p)
    n=series(p*r)
    l=series(r*r)
    t=np.minimum(edges[1:],np.maximum(edges[:-1],n/l))
    return (m-2*n*t+l*t**2).min(axis=0)


def check_report(row,pairs):
    mode=row['mode']
    raw=mode in ('raw','raw_adcerr')
    def col(key):
        return np.array([[float(v[key]) for v in each] for each in pairs])
    x,y=col('raw' if raw else 'adc')
    e=col('raw_err')
    f=col('adc_err')
    sx,sy=(np.maximum(e,f) if mode in ('max','guard') else e if mode in ('raw','adc_rawerr') else f)
    n=len(x)
    assert n==int(row['n'])
    equal(row['lag_max'],np.max(abs(np.diff(col('mjd'),axis=0))))
    vals=minima(x,y,sx,sy,mode=='guard')
    equal(row['q_lo'],vals[0])
    assert int(row['skip'])==vals[1:].argmin()+1
    equal(row['loo'],tail(min(vals[1:]),n-2))
    p=tail(vals[0],n-1)
    equal(row['p'],p)
    equal(row['p_all'],min(1.,15052*p))
    equal(tail(float(row['critical']),n-1),.05/15052)
    slope,offset=float(row['slope']),float(row['offset'])
    v=(sy+sx*slope)**2 if mode=='guard' else sy*sy+(sx*slope)**2
    equal(row['q'],sum((y-slope*x-offset)**2/v))
    assert 0<=float(row['q'])-float(row['q_lo'])<.05
    k=Fraction(row['kbox'])
    for sign in (-1,1):
        assert boxes(x,y,sx,sy,k+sign*Fraction(1,10**9))==(sign>0)


def detected(x,y,sx,sy,q):
    # Independent dyadic branch-and-bound. A clear cell disproves
    # rejection. Cells with a high lower bound can be discarded.
    live=np.ones(len(x),dtype=bool)
    i=np.arange(len(x))
    l=np.zeros(len(x))
    for depth in range(15):
        half=2.**(-1-depth)
        center=l+half
        def denominator(t):
            return ((1-t[:,None])*sy)**2+(t[:,None]*sx)**2
        w=1/np.maximum(denominator(l),denominator(l+2*half))
        a=x[i]
        b=y[i]
        r=a+b
        u=r-np.average(r,axis=1,weights=w)[:,None]
        v=b-np.average(b,axis=1,weights=w)[:,None]
        t=np.clip((u*v*w).sum(axis=1)/(u*u*w).sum(axis=1),l,l+2*half)
        keep=((v-t[:,None]*u)**2*w).sum(axis=1)<q
        live[i[keep&(depth==14)]]=False
        d=b-t[:,None]*r
        wi=1/denominator(t)
        d-=np.average(d,axis=1,weights=wi)[:,None]
        live[i[(d*d*wi).sum(axis=1)<q]]=False
        keep&=live[i]
        if not np.any(keep):
            break
        i=np.tile(i[keep],2)
        l=np.r_[l[keep],center[keep]]
    return live.mean()


def draws(pairs,seed,rows):
    def col(key):
        return np.array([[float(r[key]) for r in b] for b in pairs])
    n=len(pairs[0])
    ts=col('mjd')
    levels=np.median(col('raw'),axis=1)/10
    limits=[]
    for p in (.05,.05/15052):
        a,b=0,500
        for _ in range(55):
            m=(a+b)/2
            if tail(m,n-1)>p:
                a=m
            else:
                b=m
        limits.append(b)
    rng=np.random.Generator(np.random.PCG64(seed))
    z=rng.standard_normal((4096,2*n))
    e=rng.standard_normal((2,4096,n))
    for delay in (0,180,540,900):
        t=np.r_[ts[0],ts[1]-delay]
        dist=abs(t[:,None]-t)
        kernel=(5*np.exp(-dist/300)-np.exp(-dist/60))/4
        value,basis=np.linalg.eigh(kernel)
        q=(z@basis*np.sqrt(np.maximum(0,value)))@basis.T
        for mode in ('raw','adc'):
            row,=[r for r in rows if int(r['delay'])==delay and r['mode']==mode]
            a,b=col(mode+'_err')
            x=levels[0]*q[:,:n]+e[0]*a
            y=levels[1]*q[:,n:]+e[1]*b
            for key,t0 in zip(('local','detect'),limits):
                equal(row[key],detected(x,y,a,b,t0))
            if not delay:
                equal(row['sync'],detected(x,levels[1]*q[:,:n]+e[1]*b,a,b,limits[0]))


def main():
    data=rows('-flux')
    args=[a for a in sys.argv[1:] if a!='--draws']
    if args:
        source(args[0],data)
    assert len(data)==181 and sum(r['visit']=='0' for r in data)==5
    reports,rates,trials=rows(''),rows('-rate'),rows('-power')
    assert (len(reports),len(rates),len(trials))==(36,108,96)
    for j,key in enumerate(IDS):
        items=[x for x in data if x['id']==key]
        matches=[]
        for x in items:
            alternatives=[y for y in items if y['band']!=x['band'] and
                          abs(Fraction(x['mjd'])-Fraction(y['mjd']))<=2]
            if alternatives:
                assert len(alternatives)==1 and alternatives[0]['visit']==x['visit']!='0'
                if x['band']=='W1':
                    matches.append((x,alternatives[0]))
            else:
                assert x['visit']=='0'
        pairs=list(zip(*sorted(matches,key=lambda pair:float(pair[0]['mjd']))))
        assert [int(r['visit']) for r in pairs[0]]==list(range(1,len(matches)+1))
        for mode in MODES:
            row,=[r for r in reports if r['id']==key and r['mode']==mode]
            check_report(row,pairs)
        for mode in ('raw','adc'):
            for k in (1,2,3):
                for width in (0,1,7):
                    r,=[r for r in rates if r['id']==key and r['mode']==mode and
                         int(r['k'])==k and int(r['width'])==width]
                    v=Fraction(r['rate'])
                    step=Fraction(1,10**10)
                    assert possible_rate(items,mode,k,width,v+step)
                    assert v<step or not possible_rate(items,mode,k,width,v-step)
        sims=[r for r in trials if r['id']==key]
        assert {(r['mode'],int(r['delay'])) for r in sims}=={
            (m,t) for m in ('raw','adc') for t in (0,30,90,180,365,540,730,900)}
        for r in sims:
            assert int(r['draws'])==4096 and 0<=float(r['detect'])<=float(r['local'])<=1
            assert 0<=float(r['sync'])<.05
            for k in ('detect','local','sync'):
                equal(4096*float(r[k]),round(4096*float(r[k])))
        if '--draws' in sys.argv:
            draws(pairs,41000+j,sims)
    print('Checked 181 fluxes, 88 pairs, 36 profile bounds, all deletions, 108 rational rate checks.')
    if '--draws' in sys.argv:
        print('Reproduced 48 injections and all synchronized null checks.')


if __name__=='__main__':
    main()
