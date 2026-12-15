"""Independent checks for supplement 19. No Einstein PDE solver is used."""
import csv
import json
from fractions import Fraction as Q
from math import isqrt
from pathlib import Path

import mpmath as mp
import sympy as sp

ROOT = Path(__file__).resolve().parents[1]


def identities():
    # Total V derivative of r D_u in null coordinates. O denotes Omega^2.
    r, ru, rv, ruu, O, su, fu, fv, L = sp.symbols('r ru rv ruu O su fu fv Lambda')
    ruv = -(1-L*r**2)*O/(4*r) - ru*rv/r
    fuv = -(ru*fv+rv*fu)/r
    suv = -ruv/r-fu*fv/2+L*O/4
    assert sp.cancel(suv-ru*rv/r**2-O/(4*r**2)+fu*fv/2) == 0
    ruuv = sum(ruv.diff(k)*v for k, v in
               [(r,ru), (ru,ruu), (rv,ruv), (O,2*su*O)])
    constraint = r*(ruu-2*su*ru+r*fu**2/2)
    assert sp.cancel(sum(constraint.diff(k)*v for k,v in
                         [(r,rv), (ru,ruv), (ruu,ruuv), (su,suv), (fu,fuv)])) == 0
    mass = r*(1 - L*r**2/3 + 4*ru*rv/O)/2
    dm = sum(mass.diff(k)*v for k,v in
             [(r,ru), (ru,2*su*ru-r*fu**2/2), (rv,ruv), (O,2*su*O)])
    assert sp.cancel(dm + rv*r**2*fu**2/O) == 0
    B, u = sp.symbols('B u', positive=True)
    db = B**3/(3*(1-L*B**2))
    h = sp.log(B)-L*(B**2-1)/2
    assert sp.cancel(h.diff(L)+db*h.diff(B)-(3-B**2)/6) == 0
    assert sp.cancel(1-3/(1-u)**2+2/(1-u)**3-u**2*(3-u)/(1-u)**3) == 0
    # Extra cost on the right interval and the universal square-root coefficient.
    cost = -sp.log(1-u)-u+u**2/2
    assert sp.limit(cost/u**2,u,0) == 1
    gap = u**2*(3-u)/(1-u)**3
    assert sp.simplify(sp.limit(2*B*u/sp.sqrt(gap),u,0,dir='+')-2*B/sp.sqrt(3)) == 0
    # Invert the cubic coefficient in (49).
    d, p, n = sp.symbols('d p n')
    mu = d/p+n*d**3/(2*p**4)
    assert sp.series(p*mu**2/2-3*n*mu**4/8, d, 0, 6).removeO().expand() == (
        d**2/(2*p)+n*d**4/(8*p**4))


def root(x):
    # Positive rational lower bound on the square root.
    scale = 10**16
    return Q(isqrt(x.numerator*scale**2//x.denominator), scale)


def rational():
    pi, log2 = Q('3.14159'), Q('.69315')
    p0 = 99*pi/400-log2/10-Q(49,600)
    n0 = 1193*Q('3.14160')/16000+737*log2/20000+Q(1894981,4800000)
    for p,n,m,d,target in [
        (p0, n0, Q('.395'), log2-Q(3,40)-Q('.39'), Q('.2294')),
        (Q(29,300), Q(1673,200000), Q('.04'), log2-Q(3,10)-Q('.39'), Q('.00386'))
    ]:
        assert (m*p)**2 > target**2 * (1+m*m*n/p) and target > d
    assert 4**2 > Q(4,9) * Q(13,4)**3
    assert 34 < (6*Q(16,25)+2)**2
    assert 2*Q('.395') < 2*(root(Q(2))-1)
    assert Q('.04') < 1/(2*(Q('1.08')+Q('.395')))
    x0 = lambda r: (r-Q(1,4))**2/r if r <= Q(7,4) else 3*(1-1/r)
    k2 = lambda r: 1/(1+x0(r)/2)
    knots = list(map(Q, '.81 1 1.25 1.40 1.55 1.75 2 2.50 3 4'.split()))
    low = list(map(Q, '.750 .780 .807 .836 .863 .899 .941 1.061 1.168'.split()))
    high = list(map(Q, '.745 .7798 .801 .821 .847 .878 .938 .994 1.098'.split()))
    assert 2*(root(Q(2))-1)*root(k2(knots[0])) > low[0]
    for l,r,a,b in zip(knots,knots[1:],low,high):
        points = [l,r]+[q for q in [Q(7,4),Q(9,5)] if l<=q<=r]
        v = min(root(q)*k2(q) for q in points)
        if l >= 1:
            v += root(l)*max(Q(0),root(k2(r))-2*(1-root(1-Q(3,4)/l)))**2
        assert v > a > b and b**2 > Q('.395')**2*Q(25,9)*(Q(7,9)+r/2)
    rho = Q('.497')
    for B, lo, hi in [(Q(2), '-.0061','-.0060'),(Q('2.3'),'.0029','.0030'),
                      (Q('2.9'),'-.0030','-.0029')]:
        w = (rho*B-1)/(rho*B+1)
        err = 2*abs(w)**17/(17*(1-w**2))
        mid = 2*sum(w**j/j for j in range(1,17,2))-3*(B-2)*(B**2-2+rho**2)/(2*B**3)
        assert Q(lo) < mid-err <= mid+err < Q(hi)


def merger():
    mp.mp.dps = 45
    A = 4-2*mp.log(2)
    for i in range(2, 11):
        eps = mp.mpf(10)**(-i)
        # Independent trigonometric form of the smaller Kottler root for M=2/3.
        B = 4*mp.sin(mp.asin(mp.sqrt(1-eps))/3)/mp.sqrt(1-eps)
        assert abs(B - (1-eps)*B**3/12 - mp.mpf(4)/3) < mp.mpf('1e-40')
        q = 10*mp.quad(lambda r:(1-r**2/4)/r,[B,2])
        lo = (2*(2-B)-A*q)/mp.sqrt(eps)
        hi = (2*(2-B)+A*15*eps/ mp.mpf('3.2'))/mp.sqrt(eps)
        assert 0 < q < 1 and lo < 4/mp.sqrt(3) < hi
        if i == 10:
            assert abs(lo-mp.mpf('2.30929618')) < mp.mpf('5e-9')
            assert abs(hi-mp.mpf('2.30950582')) < mp.mpf('5e-9')


def quadrature():
    mp.mp.dps = 45
    log2, pi = mp.log(2), mp.pi
    PL = 99*pi/400-log2/10-mp.mpf(49)/600
    NL = 1193*pi/16000+737*log2/20000+mp.mpf(1894981)/4800000
    branches = [(mp.mpf('.5'),mp.mpf(1),lambda r: 2*((.5/r)**2+(1-.5/r)**2),
                 PL, NL, 'mu_l'),
                (mp.mpf(1),mp.mpf(2),lambda r: 2,
                 mp.mpf(29)/300, mp.mpf(1673)/200000, 'mu_r')]
    for lo,hi,f,p,n,_ in branches:
        c = lambda r: 1-r*r/5
        assert abs(mp.quad(lambda r:c(r)**2/(r**2*f(r)),[lo,hi])-p) < mp.mpf('1e-40')
        assert abs(mp.quad(lambda r:c(r)**4/(r**4*f(r)**3),[lo,hi])-n) < mp.mpf('1e-40')
    with (ROOT/'data/kottler.csv').open(encoding='utf-8') as stream:
        data = [dict((k,mp.mpf(v)) for k,v in row.items()) for row in csv.DictReader(stream)]
    payload = (ROOT/'assets/kottler-data.js').read_text().strip().split('=',1)[1]
    assert data == json.loads(payload[:-1],parse_float=mp.mpf)
    assert len(data)==273
    last = 0
    for i,row in enumerate(data):
        assert row['J'] >= last
        if i and data[i-1]['mu_l'] > 0:
            assert row['J'] > last
        last = row['J']
        assert abs(2*mp.sqrt(last)-row['coeff']) < mp.mpf('1e-14')
        if i%19 and i not in {1,2,3,4,5,229,230,231,272}:
            continue
        value = series = 0
        for lo,hi,f,p,n,key in branches:
            mu = row[key]
            g = lambda r: mu*c(r)/(r*f(r))
            cost = mp.quad(lambda r:c(r)*(1-g(r)/mp.sqrt(1+g(r)**2))/r,[lo,hi])
            edge = mp.log(hi/lo)-(hi**2-lo**2)/10
            delta = max(0, edge-row['lam'])
            assert abs(cost-min(edge,row['lam'])) < mp.mpf('2e-14')
            assert mu >= 0 and (delta < mp.mpf('1e-15') or mu > 0)
            value += mp.quad(lambda r:f(r)/mp.sqrt(1+g(r)**2),[lo,hi])
            series += delta**2/(2*p)+n*delta**4/(8*p**4)
        assert abs(value-row['J']) < mp.mpf('2e-14')
        assert abs(4-2*log2-value-row['loss']) < mp.mpf('2e-14')
        assert abs(series-row['loss4']) < mp.mpf('2e-14')


if __name__ == '__main__':
    identities()
    rational()
    merger()
    quadrature()
    print("OK: null constraints, renormalized mass, (49), 9 rational intervals, "
          "two switches, (57)-(60), 273 rows and independent quadrature.")
