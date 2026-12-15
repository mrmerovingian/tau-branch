"""One parameter experiment for the joint compactness and tidal limit.

The quadrature is illustrative. Interval checks for the small-gap term
are separate in tests/check_critical.py. M=1 and rho=1/2 throughout the table.
"""
import csv
from functools import lru_cache
import json
import math
from pathlib import Path
import numpy as np
from numpy.polynomial.legendre import leggauss

ROOT = Path(__file__).resolve().parents[1]


def ceiling(M,rho):
    A=2*(2*M+rho-2*rho*rho+2*rho*math.log(rho))
    return max(math.log(1/rho),math.log(2*M)),math.sqrt(A)/rho


@lru_cache(None)
def rule(n):
    return leggauss(n)


def side(lo,hi,rho,left,lam,n=64):
    x,w=rule(n)
    r=lo+.5*(hi-lo)*(x+1)
    w=.5*(hi-lo)*w
    f=2*((rho/r)**2+(1-rho/r)**2) if left else np.full_like(r,2.)
    p=r*f
    if lam>=math.log(hi/lo):
        return float(w@f),0.
    if lam==0:
        return 0.,None
    a,b=0.,max(p)*math.sqrt(math.log(hi/lo)/lam)
    # (1 - mu/hypot(p,mu)) <= p²/(2 mu²) for mu>0.
    for _ in range(60):
        mu=(a+b)/2
        h=np.hypot(p,mu)
        cost=(w/r)@((p/h)*(p/(h+mu)))
        if cost>lam:
            a=mu
        else:
            b=mu
    return float(w@(f*p/np.hypot(p,b))),float(b)


@lru_cache(None)
def support(n):
    left,ml=side(.5,1.,.5,True,.48,n)
    right,mr=side(1.,2.,.5,False,.48,n)
    return left+right,ml+mr


def row(lam,n=64):
    assert lam>=0
    threshold,cap=ceiling(1.,.5)
    left,ml=side(.5,1.,.5,True,lam,n)
    right,mr=side(1.,2.,.5,False,lam,n)
    lower=math.sqrt(left+right)/.5
    upper=min(cap,4.25607*(lam/(1+lam/(2*math.log(4))))**.25)
    if lam<.48:
        # Section 14 with both multipliers fixed at lambda=0.48.
        value,slope=support(n)
        upper=min(upper,math.sqrt(value+slope*(lam-.48))/.5)
    if lam>=threshold:
        assert abs(lower-cap)<1.e-11
        lower=cap
    if lam>=.48:
        upper=lower
    return dict(lam=lam,lower=lower,upper=upper,muL=ml,muR=mr,
                regime='plateau' if lam>=threshold else 'exact' if lam>=.48 or not lam else 'bounds')


def table():
    samples=sorted([i/200 for i in range(201)]+[math.log(2)])
    rows=[{k:round(float(v),12) if isinstance(v,float) else v
           for k,v in row(lam).items()} for lam in samples]
    with (ROOT/'data'/'critical.csv').open('w',newline='',encoding='utf-8') as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)
    (ROOT/'assets'/'critical-data.js').write_text(
        'window.criticalData = '+json.dumps(rows,separators=(',',':'))+';\n', encoding='utf-8')
    for lam in (.001,.1,.4,.48,.5,.6,.69,math.log(2)):
        print(row(lam))


if __name__=='__main__':
    table()
