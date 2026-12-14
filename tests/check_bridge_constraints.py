"""Check roots, vacuum matching and lengths with independent quadratures."""
import csv
from decimal import Decimal as D, localcontext
from math import asin, cos, fsum, isclose, pi, sin, sqrt
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/'analysis'))
import bridge_constraints as bridge
from sky_constraints import bump, conformal


def cap_integrals(eps, n=16384):
    """Use the physical flow through shells, not the equatorial mass formula."""
    step, a = pi/n, 1/cos(.15)
    field = conformal(eps*cos(.36)/cos(.15), n, .6, lambda x: bump(x, 1.30, .08))
    to_maximum = step*a*(.5*(field[0]**2+field[n//2]**2)
                         + fsum(v*v for v in field[1:n//2]))
    flux = []
    for i in range(2, n//2):
        x = step*i
        speed = eps*(bump(x, 1.30, .08)+.6*bump(x, .91, .07))
        if speed:
            v = field[i]
            derivative = (field[i-2]-field[i+2]+8*(field[i+1]-field[i-1]))/(12*step)
            r = a*v*v*sin(x)
            grad = cos(x)+2*sin(x)*derivative/v
            flux.append(.25*speed**2*r*r*grad*a*v*v)
    return step*fsum(flux), to_maximum


def interval(s, maximum, angle, n=32768):
    """Simpson integration after removing both simple zeros by sin² substitution."""
    dx = angle/n
    def value(i):
        r = s+(maximum-s)*sin(i*dx)**2
        return 2*sqrt(r/(r+s+maximum))/cos(.15)
    return dx/3*(value(0)+value(n)+fsum((4 if i%2 else 2)*value(i) for i in range(1, n)))


def verify_decimal(row):
    """Use the raw CSV strings to resolve the tiny difference of the two radii."""
    with localcontext() as ctx:
        ctx.prec = 48
        m, s, b, c, d, gap = [D(row[k]) for k in
                              ('mass', 'r_star', 'r_b', 'r_cos', 'r_max', 'gap')]
        h = D(str(sin(.15)))
        q = 1-h*h
        assert 0 < 2*m < s < b < 3*m < D(row['r_cut']) < c < 1 < d
        for r, scale in ((s, q), (d, q), (b, 1), (c, 1)):
            assert abs(r-2*m-scale*r**3) < D('2e-30')*r
        assert abs((b-s)/gap-1) < D('2e-18')
        assert abs((gap/m**3-8*h*h)/m**2-96*(1-q*q)) < D('1e-6')
        weyl, kretschmann = D(row['weyl2_star']), D(row['kretschmann_star'])
        assert abs(weyl*s**6/(48*m*m)-1) < D('1e-30')
        assert kretschmann-weyl == 24


def check():
    with (ROOT/'data'/'bridge-constraints.csv').open() as stream:
        records = list(csv.DictReader(stream))
    assert [float(x['eps']) for x in records] == [.08, .04, .02, .01]
    largest = 0.
    for record in records:
        verify_decimal(record)
        r = {k: float(v) for k, v in record.items()}
        eps, mass, star = r['eps'], r['mass'], r['r_star']
        actual = bridge.compute(eps)
        for key, value in actual.items():
            assert isclose(value, r[key], rel_tol=1.e-12, abs_tol=1.e-15 if
                           key == 'seam_residual' else 0.)
        assert r['seam_residual'] < 1.e-13 and r['mass_diff'] < 1.e-15
        assert max(r['length_diff'], r['quadrature_diff']) < 1.e-12
        assert .996 < r['r_cut'] < .998 and r['gamma_cut'] < -.167 and r['f_cut'] > .0037
        assert r['theta_star'] == -2*sin(.15) and r['f_star'] < 0
        m2, to_max = cap_integrals(eps)
        assert abs(m2/mass-1) < 1.e-11
        top = r['r_max']
        ang = asin(sqrt((r['r_cut']-star)/(top-star)))
        half = interval(star, top, ang)
        entire = interval(star, top, pi/2)
        pole = to_max+entire-half
        error = max(abs(half-r['l_throat_cut']), abs(pole-r['l_pole_cut']),
                    abs(2*(entire+to_max)-r['l_total']))
        largest = max(largest, error)
        assert error < 2.e-13
        tiny = asin(sqrt(r['gap']/(top-star)))
        assert abs(interval(star, top, tiny, 32)/r['l_trapped_half']-1) < 1.e-13
        assert abs(r['l_trapped_half']/mass**2-8*sin(.15)) < 2.e-7
    print('Проверены четыре амплитуды. Расхождение длин', format(largest, '.3g'))


if __name__ == '__main__':
    check()
