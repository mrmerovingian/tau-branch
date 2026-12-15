"""Check the signed junction, critical radii and sampled proper times without plotting."""
import csv
from fractions import Fraction
from itertools import groupby
from math import ceil, isclose, sqrt
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'analysis'))
import bubble_branch as model


def read(suffix=''):
    with (ROOT / 'data' / ('bubble-branch' + suffix + '.csv')).open() as stream:
        return list(csv.DictReader(stream))


def close(v, expected):
    assert isclose(v, expected, rel_tol=2e-12, abs_tol=2e-12), (v, expected)


def check_thresholds():
    for alpha in (.05, .25, .5, 1., 2., 8.):
        ms, mc, y = model.thresholds(alpha)
        assert 0 < ms < mc < 1
        a, b = 1 + alpha**2, alpha**2 - 1
        assert a*y > 1
        close(a*a*y*y - b*y, 2)
        close(ms**2*a, 1)
        close(model.speed2(ms, ms, alpha), 0)
        xc = (mc*y)**(1/3)
        assert mc < xc < 1
        close(model.speed2(xc, mc, alpha), 0)
        for mu in (ms/2, (ms+mc)/2):
            lo, hi = model.turning(mu, alpha)
            assert mu <= lo < (mu*y)**(1/3) < hi <= 1
            for x in (lo, hi):
                close(model.speed2(x, mu, alpha), 0)
                bi, bo = model.signs(x, mu, alpha)
                close(bi**2, 1-x*x)
                close(bo**2, 1-mu/x)
            assert (model.signs(lo, mu, alpha)[1] > 0) == (mu < ms)
            assert model.signs(hi, mu, alpha)[1] < 0
    # A second kind of tangency, on the de Sitter side.
    close(model.signs(1., .75, .5)[0], 0)
    close(model.speed2(1., .75, .5), 0)


def check_summary(row):
    name = row['case']
    m = float(row['mu'])
    m2 = dict(low=Fraction(1, 4), horizon=Fraction(1, 2), split=Fraction(37, 50)**2,
              critical=Fraction(16, 27), high=Fraction(17, 20)**2)[name]
    close(m*m, float(m2))
    close(float(row['mu_s']), 1/sqrt(2))
    close(float(row['mu_c']), 4/sqrt(27))
    close(float(row['x_s'])**3, m/2)
    xm = float(row['x_m'])
    close(xm**6, m*m/2)
    close(float(row['U_min']), 1.5*xm*xm-1)
    if name == 'high':
        assert row['x_lo'] == row['x_hi'] == '' and 27*m2 > 16
    elif name == 'critical':
        assert row['x_lo'] == row['x_hi'] == row['x_m'] and 27*m2 == 16
        close(xm*xm, 2/3)
    else:
        # Exact signs of x^4 U(x) at rational endpoints bracketing each simple root.
        def polynomial(x):
            return x**6 - x**4 + m2/4
        for key, sign in [('x_lo', 1), ('x_hi', -1)]:
            root, tol = Fraction(row[key]), Fraction(1, 10**13)
            assert sign*polynomial(root-tol) > 0 > sign*polynomial(root+tol)
    return m


def check_exterior_lambda():
    # alpha=1, use exact rationals to check the local contracting counterexample.
    lam = Fraction(9, 10)
    x0, mu = Fraction(20, 29), Fraction(9600, 29**3)
    a = 2-lam

    def beta(x):
        return (mu-a*x**3)/(2*x*x)

    def f(x):
        return 1-mu/x-lam*x*x

    def speed2(x):
        return beta(x)**2 - f(x)

    assert beta(x0) == Fraction(1, 29) and beta(x0)+x0 == Fraction(21, 29)
    assert speed2(x0) == 0 and f(x0) == Fraction(1, 841)
    df = mu/x0**2-2*lam*x0
    du = 2*beta(x0)*(-mu/x0**3-a/2) - df
    assert df < 0 and du == Fraction(17, 58)
    start = Fraction(69, 100)
    assert start > x0 and min(beta(start), f(start), speed2(start)) > 0
    assert speed2(Fraction(7, 10)) > 0 > f(Fraction(7, 10))
    # The weaker local ingoing-sign criterion fails even at small positive lambda.
    mu = Fraction(1, 2)
    for lam in (Fraction(1, 100), Fraction(1, 10000)):
        a = 2-lam
        assert speed2(Fraction(7, 10)) < 0 < speed2(Fraction(1))
        assert f(Fraction(101)) < 0


def propagate(x, v, delta, mu):
    """RK4 in T from the acceleration, with no square root or turning prescription."""
    assert delta > 0
    count = ceil(delta/.0002)
    h = delta/count

    def a(r):
        return r - mu*mu/(2*r**5)

    for _ in range(count):
        a1 = a(x)
        v2, a2 = v+h*a1/2, a(x+h*v/2)
        v3, a3 = v+h*a2/2, a(x+h*v2/2)
        v4, a4 = v+h*a3, a(x+h*v3)
        x += h/6*(v + 2*v2 + 2*v3 + v4)
        v += h/6*(a1 + 2*a2 + 2*a3 + a4)
    return x, v


def check_paths(masses):
    path_data = read('-paths')
    branches = set()
    worst = 0.
    for key, group in groupby(path_data, key=lambda r: (r['case'], r['branch'])):
        name, branch = key
        assert key not in branches
        branches.add(key)
        mu = masses[name]
        previous = None
        zeros = []
        for row in group:
            t, x, v, bi, bo, pi, mi, po, mo = (float(row[c]) for c in model.PATH[2:])
            close(bi-bo, x)
            close(bi*bi-v*v, 1-x*x)
            close(bo*bo-v*v, 1-mu/x)
            for value, expected in zip((pi, mi, po, mo), (bi, -bi, bo, -bo)):
                close(value*x/2, v+expected)
            if branch in ('large', 'outer_up', 'up'):
                assert mo > 0
            if branch == 'large':
                assert bo < 0
            if name == 'low' and branch == 'small':
                assert bo > 0
            if name == 'horizon' and branch == 'small':
                assert bo >= 0
            if bo == 0:
                zeros.append((v, x))
                if name == 'horizon':
                    assert v == po == mo == 0
                    close(x - mu*mu/(2*x**5), -1/(2*mu))
                else:
                    assert x < mu and po*mo > 0
            if previous:
                t0, x0, v0 = previous
                X, V = propagate(x0, v0, t-t0, mu)
                worst = max(worst, abs(x-X), abs(v-V))
            previous = t, x, v
        assert len(zeros) == {('horizon', 'small'): 1, ('split', 'small'): 2,
                              ('critical', 'inner_up'): 1, ('critical', 'inner_down'): 1,
                              ('high', 'up'): 1, ('high', 'down'): 1}.get(key, 0)
    assert len(branches) == 13 and len(path_data) == 1961 and worst < 1e-9, worst
    print(f'OK: {len(branches)} trajectories, {len(path_data)} samples, max RK4 step discrepancy {worst:.3g}')


if __name__ == '__main__':
    check_thresholds()
    check_exterior_lambda()
    check_paths({r['case']: check_summary(r) for r in read()})
