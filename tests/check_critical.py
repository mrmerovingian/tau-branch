"""Integer bounds in (49), and independent quadrature, algebra and limit checks.
Run tests/check_dual_cert.py before this script to establish the input enclosures.
"""
import sys
import math
from pathlib import Path
from fractions import Fraction as Q
import mpmath as mp
import sympy as sp
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'analysis'))
import critical
if not __debug__:
    raise RuntimeError('Use Python without -O to enable all checks')

from check_dual_cert import UNIT as u, box
from math import isqrt
import numpy as np

m, i, j = 2**18, 132560, 132588
dx = u // m
z = dx * np.arange(j, dtype=np.int64)
a, A, p, P = box(z, z+dx, np.maximum(i*dx-z-dx, 0), j*dx-z)

def integrate(n, values, slopes, up):
    total = b = 0
    for x, y in zip(values[:n].tolist(), slopes[:n].tolist()):
        t = max(0, (max if up else min)(b, b+y))
        total += isqrt(x*t*(t+m*x)) + up
        b += y
    return total

lo = integrate(i, a, p, 0)
hi = integrate(j, A, P, 1)
den = m*m*isqrt(u)**3
assert (lo, hi, den) == (106399613170735589959, 106519734593751637451, 2**72)
assert 532201**2 < 283238*10**6 < 283247*10**6 < 532210**2
assert 3254452**2 * 283247 < 3*10**18 < 3254505**2 * 283238
assert 8*869296*4254452*lo > 125255*10*532210*den
assert 8*869358*4254505*hi < 125411*10*532201*den

print('Coefficient of the square root loss in B: 1.25255 < C < 1.25411')


def algebra():
    r,rho,c,k,mu,f,s,sigma,R=sp.symbols('r rho c k mu f s sigma R',positive=True)
    primitive=2*(r-2*rho*sp.log(r)-2*rho**2/r)
    assert sp.factor(primitive.diff(r)-2*((rho/r)**2+(1-rho/r)**2))==0
    assert sp.factor((1-sigma)**2+sigma*(2-sigma)-1)==0
    # Price with proportion y, sigma=sqrt(1-y²).
    theta=s*(1-sigma)/2
    assert sp.factor(theta*(s-theta)-s**2*(1-sigma**2)/4)==0
    assert sp.factor(s**2*(1-sigma**2)/(4*(1-theta)*R)-s**2*(1-sigma**2)/(2*R*(2-s+s*sigma)))==0
    D=sp.sqrt((r*f)**2+mu**2)
    y=r*f/D
    assert sp.simplify((f*y-mu/r*(1-mu/D))-(D-mu)/r)==0
    assert sp.simplify((D-mu)/r**2-(f*f)/(D+mu))==0
    # Radial cap leads to the same density for arbitrary M,rho.
    M=sp.symbols('M',positive=True)
    A=2*(2*M+rho-2*rho**2+2*rho*sp.log(rho))
    assert sp.simplify(primitive.subs(r,1)-primitive.subs(r,rho)+2*(2*M-1)-A)==0

def trial_interval(lam, multiplier, left, n=16384):
    # Midpoint bounds for the cost and objective at a fixed rational multiplier.
    start,end=(Q(1,2),Q(1)) if left else (Q(1),Q(2))
    dx=(end-start)/n
    scale=10**13
    def down(x):
        return (x.numerator*scale)//x.denominator
    cost=value=0
    for i in range(n):
        r=start+dx*Q(2*i+1,2)
        p=2*r-2+1/r if left else 2*r
        D2=p**2+multiplier**2
        lower=Q(isqrt((D2.numerator*scale**2)//D2.denominator),scale)
        assert lower>Q(4,5) and lower>=multiplier
        cost+=down((1-multiplier/lower)/r)
        value+=down(p*p/(lower*r))
    # |(p²/(rD))''|, |((1-mu/D)/r)''| < 300 on both sides.
    error=Q(300,24*n*n)+Q(100,scale)
    cost=cost*dx/scale
    value=value*dx/scale
    low=(value-error)*min(1,lam/(cost+error))
    high=value+error+multiplier*(lam-cost+error)
    assert low<=high
    return low,high


def certified():
    # The upper bound over all graphs uses the analytic result of section 15.
    for lam,ml,mr,low,high in [
            (Q(1,2),Q(25615724,10**8),Q(80823526,10**8),3170597,3170599),
            (Q(3,5),Q(11969428,10**8),Q(37641030,10**8),3219139,3219141)]:
        x,X=trial_interval(lam,ml,True)
        y,Y=trial_interval(lam,mr,False)
        assert Q(low,10**6)**2 < 4*(x+y) <= 4*(X+Y) < Q(high,10**6)**2
        print(lam,low,high,'/ 10^6')

def cutoff():
    # Section 15.1. Derive the input bounds by series with signed remainders.
    def arc(z):
        s=sum((-1)**j*z**(2*j+1)/(2*j+1) for j in range(12))
        return s,s+z**25/25
    a,b=arc(Q(1,5))
    c,d=arc(Q(1,239))
    assert Q(314159,100000)<16*a-4*d<16*b-4*c<Q(314160,100000)
    log2_lower=2*sum(Q(1,3**(2*j+1)*(2*j+1)) for j in range(12))
    log2_upper=log2_lower+Q(9,4*25*3**25)
    assert log2_upper<Q(6932,10000)
    # Evaluate (64) with lower P and upper N.
    for P,N,mu in [(Q(314159,400000),Q(814160,800000),Q(286,1000)),
                   (Q(1,4),Q(7,192),Q(905,1000))]:
        assert mu**2*P**2>Q(2135,10000)**2*(1+mu**2*N/P)
    ml,mr=Q(286,1000),Q(905,1000)
    assert (1+Q(9,2)*ml**2)**2<2
    assert (1/(2*Q(377,1000))-ml)**2>1+ml**2
    assert mr**2<Q(4,3)
    assert 4*mr/Q(3767,10000)-(4+2*mr**2)>0
    assert (4*mr/Q(3767,10000)-(4+2*mr**2))**2 < (2*mr)**2*(4+mr**2)
    z=sp.symbols('z',positive=True)
    assert sp.simplify(sp.integrate((1+z)**2/(1+z*z)**3,(z,0,1))-(sp.pi+5)/8)==0
    print('Threshold inequalities at lambda >= .48 verified.')


def quadrature():
    with mp.workdps(32):
        for lam in (.005,.1,.4,.48,.5,.6,.69):
            result=critical.row(lam)
            test=mp.mpf(0)
            for side in ['L','R']:
                mu=mp.mpf(result['mu'+side])
                a,b=(mp.mpf('.5'),1) if side=='L' else (1,2)
                p=lambda r: 2*r-2+1/r if side=='L' else 2*r
                D=lambda r: mp.sqrt(p(r)**2+mu**2)
                cost=mp.quad(lambda r:(1-mu/D(r))/r,[a,b])
                test+=mp.quad(lambda r:p(r)**2/D(r)/r,[a,b])
                assert abs(cost-lam)<2.e-14
            assert abs(2*mp.sqrt(test)-result['lower'])<1.e-13
        for M,rho in [(1,.5),(.51,.1),(4,.9),(.8,.7)]:
            threshold,cap=critical.ceiling(M,rho)
            a=critical.side(rho,1,rho,True,threshold)[0]
            b=critical.side(1,2*M,rho,False,threshold)[0]
            assert abs(mp.sqrt(a+b)/rho-cap)<2.e-12
    print('Independent quadrature and four thresholds passed.')


if __name__=='__main__':
    algebra()
    cutoff()
    for i in range(201):
        result=critical.row(i/200)
        assert 0<=result['lower']<=result['upper']+1.e-13
    for delta in (.01,.001):
        lam=math.log(2)-delta
        result=critical.row(lam)
        ratio=(4-2*math.log(2)-result['lower']**2/4)/delta**2
        assert abs(ratio-2-2/math.pi)<10*delta**2
    certified()
    quadrature()
