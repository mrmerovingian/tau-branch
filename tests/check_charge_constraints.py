"""Independent energy bounds, junctions, charge integrals and convergence."""
import csv
from fractions import Fraction as F
from math import exp, fsum, isclose, sqrt
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/'analysis'))
import charge_constraints as cc


def bounds():
    # Taylor lower bounds for exp(-2/3) and exp(1), respectively.
    a = F(2, 3)
    assert 1-a+a*a/2-a**3/6 > F(1, 2)
    assert 1+1+F(1, 2)+F(1, 6)+F(1, 24) > F(8, 3)
    assert 2/(128*F('.05'))**2 < F('.222')**2
    cost = F('.01')**2 + (F('.30')**2+F('.222')**2)/2 + (F('.002')*F('.01'))**2
    assert cost < F('.071')
    assert F('.936')/4/F('1.063')**2 > F('.20')
    assert 1+F('.02')**2-F('.02')-3*F('.002')**2-F('.01')**2 == F('.980288')
    assert 2*(1+3*F('.02')**2) < F('1.416')**2
    assert (F('1.063')**2*F('1.416')**2*F('.01'))**2 < 2*F('.017')**2


def check_shell(radius, coupling, q):
    n = 1000
    _, points, tail = cc.geometry(radius, n)
    # Integrate the normalization by the midpoint rule in the bump variable.
    u = [(2*i+1)/n-1 for i in range(n)]
    integral = .2*fsum(exp(-2*z*z/(1-z*z)) for z in u)/n
    assert abs(tail[0]-integral) < 1e-14 and integral > .05
    assert all(a >= b >= 0 for a, b in zip(tail, tail[1:]))
    assert tail[2*n//5] == 0
    for i in range(101):
        b, p = cc.cylinder(radius, q, 4+i/1000)
        assert -.5-1e-15 <= b <= .02+1e-15
        assert abs(1+.02**2+.04*b-3*radius**2-q*q-p*p/2) < 1e-14
        assert p*p/2 >= .980288-1e-14
    b0, _ = cc.cylinder(radius, q, 4)
    b1, p1 = cc.cylinder(radius, q, 4.1)
    assert b0 == -.5 and abs(b1-.02) < 1e-15
    for side in (-1, 1):
        charges = []
        for i, p in enumerate(points):
            f, df, pi, electric, rho, extra, speed = cc.fields(
                p, integral, tail[i], radius, q, side, coupling)
            assert 0 <= extra < .071 and side*rho <= 0
            assert abs(speed**2+2*extra-p['pi_scale']**2) < 1e-14
            if i == 0:
                assert abs(speed-p1) < 1e-14
                assert abs(electric-q*sqrt(2)) < 1e-14
            if i <= 2*n//5:
                assert speed**2/2 > .129
            else:
                assert f == df == pi == electric == rho == extra == 0
            # The radial energy current vanishes even for nonzero charge density.
            assert (complex(0, pi).conjugate()*df).real == 0
            charges.append(rho*p['x']**2)
        assert abs(.5*fsum(charges)/n + side*q*sqrt(2)) < 1e-14


def main():
    bounds()
    # Largest allowed radius, exactly saturated coupling, and a small-radius case.
    check_shell(.002, 64000., .01)
    check_shell(1e-8, 1e8, .01/128)
    check_shell(.002, 64000., 0.)
    with (ROOT/'data/charge-constraints.csv').open() as stream:
        saved = [{k: float(x) for k, x in r.items()} for r in csv.DictReader(stream)]
    assert len(saved) == 16
    for s, r in zip(saved, cc.rows(), strict=True):
        assert s.keys() == r.keys()
        for k, v in r.items():
            assert isclose(s[k], v, rel_tol=1e-10, abs_tol=2e-13), (k, s[k], v)
        assert s['left_q'] == s['q'] == -s['right_q']
        assert s['gauss'] < 6e-10 and s['hamiltonian'] < 2e-11 and s['mass_match'] < 2e-14
        assert s['peak_added'] < .024 and s['min_reserve'] > .485
    levels = [list(cc.rows(n))[3] for n in (500, 1000, 2000)]
    for key in ('gauss', 'hamiltonian'):
        for a, b in zip(levels, levels[1:]):
            assert 14 < a[key]/b[key] < 18
        print(key, *(f'{r[key]:.5g}' for r in levels))
    print('Charge constraints: analytic bounds, junctions and 16 rows agree.')


if __name__ == '__main__':
    main()
