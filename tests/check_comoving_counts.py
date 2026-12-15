"""Rational matched-pair checks and logarithm bounds for integer counts."""
import csv
from decimal import Decimal as D, localcontext
from fractions import Fraction as F
from itertools import product
from math import comb
from pathlib import Path

DATA=Path(__file__).resolve().parents[1]/'data'


def exact():
    for s,z,g in product((-1,1),[F(1,3),F(1,10),F(1,100)],[F(0),F(1,2),F(-2,3)]):
        def p(b,d):
            return (1+b)*(1+d)/(2*(1+b*d))
        assert p(s*z,-s*z)==F(1,2)
        a=p(s*z,g)*(1-p(0,g))
        b=p(0,g)*(1-p(s*z,g))
        q=a+b
        assert a/q==(1+s*z)/2 and q==(1-g*g)/(2*(1+s*g*z))
        for n in range(1,10):
            # Compare the raw signed difference with thinning + majority.
            u,v=p(s*z,g),p(0,g)
            def prob(h,j,w):
                return comb(h,j)*w**j*(1-w)**(h-j)
            raw=sum(prob(n,i,u)*prob(n,j,v)*F(1+((i-j)*s<0)-((i-j)*s>0),2)
                    for i in range(n+1) for j in range(n+1))
            reduced=sum(prob(n,h,q)*sum(prob(h,j,(1+z)/2)*F(1+(2*j<h)-(2*j>h),2)
                       for j in range(h+1)) for h in range(n+1))
            assert raw==reduced
            assert float(raw)<=.5*(1-float(q)*(1-(1-float(z)**2)**.5))**n
            assert 4*raw*(1-raw)>=(1-z*z)**n


def log_bounds(u):
    # -log(1-u), positive series with bounded remainder, independent of
    # the direct decimal logarithm used for tiny arguments in the generator.
    assert 0<u<D('2e-12')
    a=sum(u**k/k for k in range(1,6))
    return a,a+u**6/(6*(1-u))


def verify():
    with (DATA/'comoving-finite.csv').open() as f:
        finite={r['x']:D(r['contrast']) for r in csv.DictReader(f)}
    with (DATA/'comoving-counts.csv').open() as f:
        rows=list(csv.DictReader(f))
    assert len(rows)==len(set((r['x'],r['err'],r['bias'],r['k']) for r in rows))==351
    with localcontext() as cx:
        cx.prec=125
        for r in rows:
            e,g,lo,hi,amp=(D(r[j]) for j in ('err','bias','lo','hi','amp'))
            assert 0<lo<hi and amp==D(10)**(-int(r['k']))
            assert lo==finite[r['x']]*amp and hi==D('1.324e-6')*amp
            u=(1-(1-lo*lo).sqrt())*(1-g*g)/(2*(1+g*hi))
            for label,x,y in [('lower',hi*hi,4*e*(1-e)),('optimal',lo*lo,4*e*(1-e)),
                              ('direct',lo*lo,4*e*e),('pairs',u,2*e)]:
                n=int(r[label])
                a,b=log_bounds(x)
                assert (n-1)*b < -y.ln() <= n*a
    print('Matched-pair identities, finite enumerations and all 1404 integer bounds OK')


if __name__=='__main__':
    exact()
    verify()
