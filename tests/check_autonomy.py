"""Independent proper-time and light-travel quadrature from the exterior metric."""
import csv
from math import fsum, isclose, sqrt
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'analysis'))
from autonomy import K, LAMBDA, MODELS, OUT, S, hubble2, summary


def lapse(r, model):
    f = 1-K/r+K/r**4
    if model == 'lambda':
        return f-LAMBDA*(r*r-r**-4)
    if model == 'future' and r > S:
        moment = r**3+3*S**6/r**3-S**12/r**9+S**18/(5*r**15)-16*S**3/5
        return f-LAMBDA*moment/r
    return f


def gauss(f, a, b):
    # Eight-point Gauss-Legendre panels, no evaluation at the bounce.
    nodes = ((.1834346424956498, .3626837833783620), (.5255324099163290, .3137066458778873),
             (.7966664774136267, .2223810344533745), (.9602898564975363, .1012285362903763))
    d = (b-a)/32
    return d*fsum(w*(f(a+d*(j-x))+f(a+d*(j+x)))
                  for j in range(1, 32, 2) for x,w in nodes)


def elapsed(r, model, optical=False):
    # Integrate dt or dt/A in the independent variable z=sqrt(A-1).
    def kernel(z):
        a = 1+z*z
        if a <= S:
            lam = LAMBDA if model == 'lambda' else 0.
            travel = 2*a*a/sqrt((a*a+a+1)*(K+lam*(a**3+1)))
        else:
            travel = 2*z/sqrt(1-lapse(a, model))
        return travel/a if optical else travel

    return gauss(kernel, 0, sqrt(min(S,r)-1)) + (
        gauss(kernel, sqrt(S-1), sqrt(r-1)) if r > S else 0.)


def radius_at(t, model):
    low, high = 1., 128.
    for _ in range(48):
        r = (low+high)/2
        if elapsed(r, model) < t:
            low = r
        else:
            high = r
    return (low+high)/2


def left(r, model):
    return gauss(lambda y: 1/(y*sqrt(1-lapse(r/y, model))), 0., 1.)


def check(model, raw):
    row = summary(model)
    assert raw == {k: format(v,'.12g') if isinstance(v,float) else v or ''
                   for k,v in row.items()}
    for key in ('minus','plus'):
        r = row['r_'+key]
        assert abs(lapse(r,model)) < 1.e-13
        assert abs(elapsed(r,model)-row['t_'+key]) < 1.e-11
    assert 0 < row['early_fraction'] < .05 and row['early_u_min'] > .98
    for key, distance in [('t_hit',1), ('t_reply',2)]:
        r = radius_at(row[key], model)
        assert abs(elapsed(r, model, True)-distance) < 2.e-9
    if model == 'qos':
        assert row['eta_infty'] is None and row['r_cosmo'] is None
        assert isclose(row['early_fraction'], 1-(4**(4/3)/(3*K))**1.5)
        return

    c = row['r_cosmo']
    assert abs(lapse(c,model)) < 1.e-13
    assert abs(elapsed(c,model)-row['t_cosmo']) < 1.e-10
    assert abs(left(c,model)-row['d_at_cosmo']) < 1.e-10
    assert 1 < row['d_at_cosmo'] < 2
    assert c < row['r_center_limit'] < 1/sqrt(LAMBDA)
    for key, distance in [('t_round_limit',2), ('t_center_limit',1), ('t_088_limit',.12)]:
        r = radius_at(row[key], model)
        assert abs(left(r,model)-distance) < 1.e-9
        assert abs(elapsed(r,model,True)+distance-row['eta_infty']) < 1.e-9
    for r in (1.1, 1.99, 2., 2.01, 2.5, 10., 100.):
        assert abs((1-lapse(r,model))/r**2 - hubble2(1/r, model)) < 1.e-13
        step = 1.e-5*r
        slope = (lapse(r+step,model)-lapse(r-step,model))/(2*step)
        addition = 1 if model == 'lambda' else max(0., 1-(S/r)**6)**3
        dust = (K+LAMBDA if model == 'lambda' else K)/r**6
        assert abs((1-lapse(r,model)-r*slope)/r**2-3*(dust+LAMBDA*addition)) < 1.e-8


if __name__ == '__main__':
    assert 3*LAMBDA*S**6 < K
    assert b'\r' not in OUT.read_bytes()
    with OUT.open(encoding='utf-8') as file:
        rows = list(csv.DictReader(file))
    assert [r['model'] for r in rows] == list(MODELS)
    for name, row in zip(MODELS,rows):
        check(name, row)
    print('autonomy OK')
