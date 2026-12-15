"""Exact integer interval verification of binary shift energy certificates.

All bounds, matrices and trial vectors are rebuilt from rational numbers.
No calls to the candidate generator, eigensolvers or floating point BLAS.
"""
import csv
from fractions import Fraction as F
from math import factorial,comb,isqrt
from pathlib import Path
from functools import lru_cache

DATA=Path(__file__).resolve().parents[1]/'data'
Q=10**25


def floor(x):
    return (x.numerator*Q)//x.denominator


def box(x):
    return floor(x),-floor(-x)


def add(x,y):
    return x[0]+y[0],x[1]+y[1]


def sub(x,y):
    return x[0]-y[1],x[1]-y[0]


def mul(x,y):
    a,b=x
    c,d=y
    products=(a*c,a*d,b*c,b*d)
    return min(products)//Q,-((-max(products))//Q)


def inv(x):
    a,b=x
    assert a>0
    return Q**2//b,-((-Q**2)//a)


def sqrt_up(x):
    if x==0:
        return F(0)
    return F(isqrt(x.numerator*Q**2//x.denominator)+1,Q)


def exp_bounds(x):
    # Taylor remainder has the sign of the first omitted term for x>=0.
    assert 0<=x<=8
    s=z=F(1)
    for k in range(1,101):
        z*=-x/k
        s+=z
    return s-z,s


@lru_cache(maxsize=6)
def matrix(t,D):
    e0,e1=exp_bounds(t*t/2)
    x,y=t.numerator,t.denominator
    ns=list(range(0,2*D,2))
    roots=[isqrt(factorial(n)) for n in ns]
    S=[[None]*D for i in ns]
    for i,n in enumerate(ns):
        for j in range(i,D):
            m=ns[j]
            # Normalisation sqrt(n!)/floor(sqrt(n!)) avoids irrational factors.
            u=sum((-1)**k*comb(n,k)*comb(m,k)*factorial(k)*x**(m+n-2*k)*y**(2*k)
                  for k in range(n+1))
            w=F(u,roots[i]*roots[j]*y**(m+n))
            a,b=(e0,e1) if w>=0 else (e1,e0)
            S[i][j]=S[j][i]=(floor(a*w),-floor(-b*w))
    return S


def positive(M):
    for k,row in enumerate(M):
        assert row[k][0]>0,('nonpositive lower pivot',k,row[k])
        r=inv(row[k])
        for i in range(k+1,len(M)):
            w=mul(row[i],r)
            for j in range(i,len(M)):
                M[i][j]=sub(M[i][j],mul(w,row[j]))


def verify(r,trial):
    t,p,lo,hi,eta=(F(r[k]) for k in ('t','p','lo','hi','eta'))
    D=int(r['D'])
    c2=1-(2*p-1)**2
    c=sqrt_up(c2)
    assert (max(F(0),c-F(1,Q)))**2<=c2<=c*c
    assert 0<=lo<=hi and hi-lo<F('0.00011')
    if D==0:
        assert lo==hi==0 and exp_bounds(t*t/2)[1]<=c-F(1,Q)
        return
    assert eta>0 and len(trial[0])==D
    levels=list(range(0,2*D,2))
    G=[F(factorial(n),isqrt(factorial(n))**2) for n in levels]
    C=matrix(t,D)
    C2=matrix(2*t,D)
    # The two rays bracket the exact overlap, and all positive linear
    # combinations obey the quadratic energy inequality.
    a,b=trial
    def diag(x,y):
        return sum(x[i]*y[i]*G[i]*(levels[i]-hi) for i in range(D))
    assert diag(a,a)<0 and diag(a,b)<0 and diag(b,b)<0 and a[0]*b[0]>0
    for v,high in [(a,True),(b,False)]:
        norm=sum(v[i]**2*G[i] for i in range(D))
        z=(0,0)
        for i in range(D):
            for j in range(D):
                coeff=v[i]*v[j]
                l,h=C[i][j]
                if coeff<0:
                    l,h=h,l
                z=add(z,(l*coeff,h*coeff))
        if high:
            assert z[0]>Q*norm*c
        else:
            assert z[1]<Q*norm*(c-F(1,Q))
    # Lower bound on the whole even subspace via the exact finite Schur
    # complement bound, with omitted block >= (2D-eta) times identity.
    L=lo+eta*c
    assert 2*D-eta>L
    scale=box(eta**2/(2*D-eta-L))
    H=[[None]*D for _ in G]
    eg=box(eta)
    Gi=[box(1/g) for g in G]
    for i in range(D):
        row=[mul(v,w) for v,w in zip(C[i],Gi)]
        for j in range(i,D):
            base=G[i] if i==j else F(0)
            tail=mul(add(box(base),C2[i][j]),box(F(1,2)))
            for u,v in zip(row,C[j]):
                tail=sub(tail,mul(u,v))
            H[i][j]=sub(add(box((levels[i]-L)*base),mul(eg,C[i][j])),mul(scale,tail))
    positive(H)


def main():
    with (DATA/'shift-energy.csv').open() as f:
        rows=list(csv.DictReader(f))
    with (DATA/'shift-witness.csv').open() as f:
        witnesses=list(csv.DictReader(f))
    assert len(rows)==39 and sum(int(r['D']) for r in rows)==len(witnesses)
    assert {(F(r['t']),F(r['p'])) for r in rows}=={(F(i,8),p) for i in range(4,17)
                                                  for p in (F('.95'),F('.99'),F(1))}
    for r in rows:
        v=[z for z in witnesses if z['t']==r['t'] and z['p']==r['p']]
        assert [int(z['j']) for z in v]==list(range(int(r['D'])))
        a,b=([int(z[k]) for z in v] for k in 'ab')
        try:
            verify(r,(a,b))
        except AssertionError:
            print('Failed',r)
            raise
    print('Verified',len(rows),'binary shift energy intervals by outward integer arithmetic.')


if __name__=='__main__':
    main()
