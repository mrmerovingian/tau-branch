"""Cross-check the 1+1 propagator on exact polynomial Cauchy data.
The comparison solution comes from the flat wave Darboux transform.
"""
import csv
from fractions import Fraction as Q
from math import comb, exp, isclose, log
from pathlib import Path

ROOT=Path(__file__).resolve().parents[1]


def moment(n,d,x,h):
    # integral (y-x)^d y^n dy on [x-h,x+h]
    return sum(comb(n,i)*x**(n-i)*2*h**(d+i+1)/(d+i+1)
               for i in range(n+1) if not (i+d)%2)


def propagate(n,S,s,x,velocity):
    h=S-s
    a=moment(n,0,x,h)
    b=moment(n,2,x,h)
    if velocity:
        return s*a/2+(h*h*a-b)/(4*S)
    return s*((x-h)**n+(x+h)**n)/2+((S*S-s*s)*a+b)/(4*S*S)


def polynomials():
    count=0
    for S in [Q(1),Q(1,60),Q(17,1000)]:
        for s in [Q(0),S/7,S*Q(3,5),S]:
            for x in [Q(0),S/3,2*S]:
                for sign in (-1,1):
                    for n in range(2,12):
                        # Flat wave z=(y±(τ+S))^n.  ψ=z_τ+z/s solves
                        # ψ_ττ−ψ_yy=2ψ/s².  On τ=−S use ψ and its derivative.
                        a,b=sign*n,n*(n-1)
                        rhs=(x+sign*(S-s))**n+s*a*(x+sign*(S-s))**(n-1)
                        lhs=(propagate(n,S,s,x,False)/S+a*propagate(n-1,S,s,x,False)
                             +b*propagate(n-2,S,s,x,True)+a*propagate(n-1,S,s,x,True)/S
                             +propagate(n,S,s,x,True)/S**2)
                        assert lhs==rhs
                        count+=1
    print(count,'exact wave identities')


def detector():
    rows=list(csv.DictReader((ROOT/'data/freeze.csv').open()))
    assert len(rows)==121
    for i,row in enumerate(rows):
        p={k:float(v) for k,v in row.items()}
        n=i/4
        assert n==p['n']
        length,speed,H=1e-5,.5,40
        e=exp(-H*p['span'])
        # Do not subtract two nearby comoving coordinates at late times.
        assert isclose((1-e)*speed/H,length*(1+e),rel_tol=1e-12)
        assert isclose(p['leading'],1000*length*exp(-n)*(1+e),rel_tol=2e-14)
        assert p['leading']>.019*exp(-n)
        assert isclose(p['sufficient'],exp(-n)/100,rel_tol=2e-14)
        assert isclose(p['offset'],length*exp(-n),rel_tol=2e-14)
        assert isclose(p['remaining'],exp(-n)/H,rel_tol=2e-14)
        assert isclose(p['reach'],1.03*exp(-n)/H,rel_tol=2e-14)
    cutoff=.03+log(1.03/(40*p['distance']))/40
    assert .117<cutoff<.118
    print('motion and reach',len(rows),'threshold',cutoff)


if __name__=='__main__':
    polynomials()
    detector()
