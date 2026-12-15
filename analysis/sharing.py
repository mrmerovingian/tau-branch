"""Exact binary privacy frontier for a fixed number of bosons under uniform pure loss."""
from csv import DictWriter
from fractions import Fraction as F
from math import comb
from pathlib import Path

DATA=Path(__file__).resolve().parents[1]/'data'
TARGET=F(9,10)
CEILING=F(1,50)


def vertices(n,a,d=100):
    """Return (receiver, complement, minimum shares) with common denominator d**n."""
    assert n>=1 and 0<=a<=d
    b=d-a
    rows=[(0,0,n+1)]
    r=e=0
    for k in range(n,0,-1):
        h=comb(n,k)
        r+=h*a**k*b**(n-k)
        e+=h*b**k*a**(n-k)
        rows.append((r,e,k))
    return rows


def optimum(n,a,d=100,target=TARGET):
    """Smallest complement distance for receiver distance >= target."""
    q=d**n
    rows=vertices(n,a,d)
    if rows[-1][0]<target*q:
        return None
    if a*2<=d:
        rows=[rows[0],rows[-1]]
    for (r0,e0,k0),(r1,e1,k1) in zip(rows,rows[1:]):
        if r1>=target*q:
            w=(target*q-r0)/(r1-r0)
            return (e0+(e1-e0)*w)/q,k0,k1,w
    raise AssertionError


def minimum(a,d=100,target=TARGET,ceiling=CEILING):
    assert 0<ceiling<target<1
    if 2*a<=d:
        return None
    def feasible(n):
        q=optimum(n,a,d,target)
        return q is not None and q[0]<=ceiling
    low,high=0,1
    while not feasible(high):
        low,high=high,2*high
    while high-low>1:
        mid=(high+low)//2
        if feasible(mid):
            high=mid
        else:
            low=mid
    return high


def save(name,rows):
    with (DATA/(name+'.csv')).open('w',newline='') as f:
        w=DictWriter(f,list(rows[0]),lineterminator='\n')
        w.writeheader()
        w.writerows(rows)


def main():
    limits=[]
    curves=[]
    fronts=[]
    for a in [50,55,60,65,70,75,80,85,90,95,98,99,100]:
        h=minimum(a)
        if h:
            leak,k0,k1,w=optimum(h,a)
            prev=optimum(h-1,a) if h>1 else None
            limits.append(dict(pct=a,n=h,high=k0,low=k1,weight=float(w),pe=float((1+leak)/2),
                               prev=float((1+prev[0])/2) if prev else ''))
        for n in [*range(1,41),50,60,80,100,120,160,200,240,280,320]:
            o=optimum(n,a)
            r,e,_=vertices(n,a)[-1]
            q=100**n
            curves.append(dict(pct=a,n=n,maxp=float((1+F(r,q))/2),repeat=float((1+F(e,q))/2),
                               pe=float((1+o[0])/2) if o else '',high=o[1] if o else '',
                               low=o[2] if o else '',weight=float(o[3]) if o else ''))
            if n in [1,2,3,5,6,7,10,15,25,40,100]:
                for r,e,t in vertices(n,a):
                    fronts.append(dict(pct=a,n=n,t=t,pr=float((1+F(r,q))/2),pe=float((1+F(e,q))/2)))
    save('sharing-limits',limits)
    save('sharing',curves)
    save('sharing-front',fronts)


if __name__=='__main__':
    main()
