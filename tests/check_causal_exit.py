"""Rational enclosures for light-cone ordering and the NEC obstruction."""
import csv
from fractions import Fraction as Q
from math import isqrt
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'analysis'))
from causal_exit import LEVELS, OUT, ETA_H, ETA_S, critical, duration, nec_lower_bound, row, window

K, UNIT = Q(213,100), 10**12


def floor_sqrt(x):
    return isqrt(x.numerator*UNIT**2//x.denominator)


def eta_bounds(lo, hi, n=1024):
    # Integral in z=sqrt(1-1/A). The integrand is increasing.
    limits = floor_sqrt(1-1/lo), floor_sqrt(1-1/hi)+1
    bounds = []
    for side, end in enumerate(limits):
        total = 0
        for j in range(side,n+side):
            y = 1-Q(j*end, n*UNIT)**2
            total += floor_sqrt(4/(K*y**3*(1+y+y*y))) + side
        bounds.append(Q(total*end,n*UNIT**2))
    return bounds


def remaining_bounds(lam, n=1024):
    # On y in [0,1/2], H_qos^2 increases and the extra term decreases.
    low = high = 0
    prev, extra = Q(0), lam
    for j in range(1,n+1):
        z = Q(j,n)**3
        new = K*z/8*(1-z/8)
        added = lam*(1-16*z/5+3*z*z-z**4+z**6/5)
        assert prev < new and added < extra
        low += floor_sqrt(1/(new+extra))
        high += floor_sqrt(1/(prev+added))+1
        prev, extra = new, added
    return Q(low,2*n*UNIT),Q(high,2*n*UNIT)


def bounds():
    a, b, c, d = map(Q,['1.50435862','1.50435864','1.68390755','1.68390757'])
    f = lambda r: r**4-K*r**3+K
    assert f(a)>0>f(b) and f(c)<0<f(d)
    h0,h1 = eta_bounds(a,b)
    s0,s1 = eta_bounds(Q(2),Q(2))
    _,upper_outer = eta_bounds(c,d)
    assert h0 < ETA_H < h1 and s0 < ETA_S < s1
    assert nec_lower_bound() > Q('2.0036')
    for lam, center, detector in [(100, Q('.24'), Q('.52')), (10000, Q(0), Q('.05'))]:
        low, high = remaining_bounds(Q(lam))
        assert low < duration(lam) < high
        end = s1+high
        width = Q('.04')
        assert center+width-1 < -upper_outer
        assert center+detector-width > 0 and center+detector+width < s0
        assert end+detector < 1+h0 and end < 1+center-width
        assert end+detector < 1 if lam == 10000 else center+detector-width > upper_outer
    assert remaining_bounds(Q(1))[0]+s0-h1 > 1
    assert remaining_bounds(Q(2))[1]+s1-h0 < 1


def table():
    assert b'\r' not in OUT.read_bytes()
    with OUT.open(encoding='utf-8') as f:
        saved = list(csv.DictReader(f))
    assert len(saved) == len(LEVELS)
    prev = float('inf')
    for lam, data in zip(LEVELS, saved):
        r = row(lam)
        assert data == {k:format(v,'.12g') if v is not None else '' for k,v in r.items()}
        assert abs(duration(lam,8192)-r['d_switch']) < 5.e-10
        assert r['d_h'] < prev
        prev = r['d_h']
        end = r['eta_infty']
        for i in range(100):
            u = i/100
            assert 0 <= window(end,u) <= min(1-u,end)+1.e-13
            assert (window(end,u)>0) == (r['d_h'] < 2-2*u)
        for name in ('nec_ext_radius','nec_int_radius'):
            radius = r[name]
            if radius is None:
                continue
            # Evaluate the stress from the original, unfactored radial profile.
            mu = lambda x: 3*(float(K)/x**6+lam*(1-(2/x)**6)**3)
            h2 = lambda x: float(K)*(x**-3-x**-6) + lam*(
                1+3*2**6/x**6-2**12/x**12+2**18/(5*x**18)-16*2**3/(5*x**3))
            g = mu if name == 'nec_ext_radius' else h2
            step = .00001
            assert g(radius-step)>g(radius)<g(radius+step)
    assert .06230 < critical(2) < .06232
    assert 1.0732 < critical(1) < 1.0734


if __name__ == '__main__':
    bounds()
    table()
    print('causal exit OK')
