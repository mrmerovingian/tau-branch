"""Independent northern shooting test in the original radial variable psi."""
import csv
from math import cos, exp, isclose, pi, sin, sqrt
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/'analysis'))
import sky_constraints as sky


def shooting(eps, background, n=8192, angle=.36, center=1.1):
    """Shoot from the exact empty cap and solve psi'(pi/2) = 0 by secants."""
    a = 1/cos(angle)
    dx = pi/n

    def profile(x):
        def pulse(z):
            return exp(z*z/(z*z-1)) if -1 < z < 1 else 0.
        return eps*(pulse((x-center)/.08)+background*pulse((x-.91)/.07))

    def acceleration(x, u, w):
        p = 1+u
        return .75*(p-p**5)-.125*(a*profile(x))**2*p**5-2*w*cos(x)/sin(x)

    def solve(pole, store=False):
        p = 1+pole
        result = []
        start = n//4
        for i in range(0 if store else start, start+1):
            t = i*dx
            den = 1+(p**4-1)*sin(t/2)**2
            u = p/sqrt(den)-1
            w = p*(1-p**4)*sin(t)/(4*den**1.5)
            if store:
                result.append((u, w))
        for i in range(start, n//2):
            t, half = i*dx, dx/2
            k1 = acceleration(t, u, w)
            w2 = w+half*k1
            k2 = acceleration(t+half, u+half*w, w2)
            w3 = w+half*k2
            k3 = acceleration(t+half, u+half*w2, w3)
            w4 = w+dx*k3
            k4 = acceleration(t+dx, u+dx*w3, w4)
            u += dx*(w+2*w2+2*w3+w4)/6
            w += dx*(k1+2*k2+2*k3+k4)/6
            if store:
                result.append((u, w))
        return w, result

    x, y = -.0003, 0.
    fx = solve(x)[0]
    for _ in range(8):
        fy = solve(y)[0]
        if abs(fy) < 5.e-16:
            return solve(y, True)[1]
        x, y, fx = y, y-fy*(y-x)/(fy-fx), fy
    raise AssertionError('Shooting did not converge')


def check():
    with (ROOT/'data'/'sky-constraints.csv').open() as stream:
        saved = list(csv.DictReader(stream))
    rows = list(sky.rows())
    assert len(saved) == len(rows) == 30
    assert sky.AMPLITUDES == (.005, .01, .02, .04, .08)
    for row, old in zip(rows, saved):
        for key, value in row.items():
            assert isclose(float(old[key]), value, rel_tol=2.e-10, abs_tol=3.e-17)
        assert abs(row['mass_equator']-row['mass_shell']) < 1.e-15
        assert .999 < row['r_marginal'] < 1.
        assert 1.18 < row['chi_marginal'] < pi/2
        assert row['max_abs_psi_minus_1'] < .0003
        assert row['max_abs_dpsi'] < .001
    for eps in sky.AMPLITUDES:
        group = [r for r in rows if r['eps'] == eps]
        for field in ('psi_diff_2n', 'dpsi_diff_2n'):
            errors = [r[field] for r in group]
            assert all(x > y for x, y in zip(errors, errors[1:]))
            assert errors[-1] < 3.e-16
    for n in (255, 512):
        assert sky.conformal(0, n) == [1.]*(n+1)
        profile = sky.conformal(.08, n, .6)
        assert len(profile) == n+1 and profile == profile[::-1]
        assert profile == sky.conformal(-.08, n, -.6)
    def pair(t, sign):
        return sky.bump(t, 1.06, .035)+sign*sky.bump(t, 1.14, .035)
    assert sky.conformal(.08, 2048, .6, lambda t: pair(t, 1)) == sky.conformal(
        .08, 2048, .6, lambda t: pair(t, -1))
    assert sky.conformal(.08, 2048, .6, lambda t: pair(t, 1)) != sky.conformal(.08, 2048, .6)
    largest = 0.
    cases = [(e, 0., .36, 1.1) for e in sky.AMPLITUDES]
    cases += [(.08, bg, a, c) for bg in (.6, 1.) for a, c in ((.36, 1.1), (.15, 1.3))]
    for eps, background, angle, center in cases:
        n = 8192
        eff = eps if angle == .36 else eps*cos(.36)/cos(angle)
        u, du = sky._north(eff, n, background, lambda x: sky.bump(x, center, .08))[:2]
        other = shooting(eps, background, n, angle, center)
        error = max(max(abs(v-p), abs(w-q)) for v, w, (p, q) in zip(u, du, other))
        assert len(other) == len(u) == n//2+1 and error < 2.e-13
        largest = max(largest, error)
        # Independently classify the two future expansions from the shot data.
        signs = []
        for i, (v, w) in enumerate(other):
            t = i*pi/n
            radius = (1+v)**2*sin(t)/cos(angle)
            grad = cos(t)+2*sin(t)*w/(1+v)
            assert -sin(angle)*radius-grad < 0
            signs.append(grad-sin(angle)*radius)
        edges = [i for i in range(n//2) if signs[i] >= 0 > signs[i+1]]
        assert len(edges) == 1 and edges[0]*pi/n > center+.08
        if not background:
            row = next(r for r in rows if r['eps'] == eps and r['n'] == n)
            i = edges[0]
            assert i*pi/n < row['chi_marginal'] < (i+1)*pi/n
            assert abs(row['mass_equator']-.5*(1+u[-1])**2*(1-(1+u[-1])**4)
                       /cos(.36)) < 4.e-16
    print('Проверено 30 строк и 9 независимых решений. Расхождение', format(largest, '.3g'))


if __name__ == '__main__':
    check()
