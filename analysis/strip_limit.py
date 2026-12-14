"""One null constraint with the same scalar datum and three affine clocks."""
import csv
import math
from fractions import Fraction as Q
from pathlib import Path

OUT = Path(__file__).resolve().parents[1] / 'data' / 'strip-limit.csv'
SAMPLES = (1, 2, 4, 8, 16, 32, 64)
EPS = .1


def certificate():
    """Rational bootstrap for every x >= 1, not an error estimate for RK4."""
    one = Q(1)
    # exp(-4) < 1/54 by the first 10 terms of the series.
    assert sum(Q(4**j, math.factorial(j)) for j in range(10)) > 54
    lo, hi = Q('1.48'), Q('1.50')
    assert hi - (Q(1, 4) + Q(3, 16) + Q(6, 64) + Q(6, 256))/54 > lo
    bmin = one / (1 + (4*Q(22, 7)/3)*Q('.01')/(4*54*lo**2))
    assert bmin > Q('.999')
    assert 3*Q('2.13')*bmin > hi**4
    assert 4*Q('3.14')*Q('.01')*bmin/hi*(1-one/(2*54*lo))**2 > Q('.08')
    assert 4*Q(22, 7)*Q('.01')/lo < Q('.09')


def rhs(x, r, z, p):
    tiny = math.exp(-4*x)
    b = 1/(1+math.pi*EPS**2*tiny/(3*r*r))
    dxr = -x**p*tiny*z
    dxz = 4*math.pi*EPS**2*b*(1+dxr/(2*r))**2/(r*x**p)
    return dxr, dxz


def series(p, resolution=128):
    """Integrate in x=ln(v). Z = -R_v/h. p is the logarithmic power."""
    r, z = 1.5, 1.
    dt = 1/resolution
    for i in range((SAMPLES[-1]-1)*resolution+1):
        x = 1+i*dt
        if x in SAMPLES:
            weight = (x-1, math.log(x), 1-1/x)[p]
            yield dict(p=p, log_v=int(x), R=r, Z=z,
                       Z_lower=1+.08*weight, Z_upper=1+.09*weight,
                       input_integral=EPS**2*weight)
        a, b = rhs(x, r, z, p)
        c, d = rhs(x+dt/2, r+dt*a/2, z+dt*b/2, p)
        e, f = rhs(x+dt/2, r+dt*c/2, z+dt*d/2, p)
        g, j = rhs(x+dt, r+dt*e, z+dt*f, p)
        r += dt*(a+2*c+2*e+g)/6
        z += dt*(b+2*d+2*f+j)/6


if __name__ == '__main__':
    certificate()
    rows = [row for p in range(3) for row in series(p)]
    with OUT.open('w', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)
    print('Проверены границы для x ≥ 1. В таблице', len(rows), 'срезов.')
