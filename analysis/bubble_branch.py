"""Signed de Sitter–Schwarzschild junction. Geometry and units in notes/bubble-branch.md."""
import csv
from math import exp, fsum, log, sqrt
from pathlib import Path

DATA = Path(__file__).resolve().parents[1] / 'data'
SUMMARY = 'case alpha mu x_s x_m x_lo x_hi mu_s mu_c U_min'.split()
PATH = ('case branch T x v beta_in beta_out theta_in_p theta_in_m '
        'theta_out_p theta_out_m').split()


def signs(x, mu, alpha=1.):
    outside = (mu - (1 + alpha**2)*x**3) / (2*alpha*x*x)
    return outside + alpha*x, outside


def speed2(x, mu, alpha=1.):
    return signs(x, mu, alpha)[1]**2 - 1 + mu/x


def thresholds(alpha=1.):
    """Return mu_s, mu_c and y_m=x_m^3/mu, for strictly positive tension."""
    if alpha <= 0:
        raise ValueError('tension must be positive')
    a = 1 + alpha**2
    b = alpha**2 - 1
    y = (b + sqrt(b*b + 8*a*a)) / (2*a*a)
    # U_min + 1 = (mu/mu_c)^(2/3), evaluate the coefficient at mu=1.
    return 1/sqrt(a), (speed2(y**(1/3), 1, alpha) + 1)**(-1.5), y


def turning(mu, alpha=1.):
    """Endpoints of forbidden interval. At threshold use the double root twice."""
    if mu <= 0:
        raise ValueError('positive Schwarzschild mass required')
    mu_s, mu_c, y = thresholds(alpha)
    xm = (mu*y)**(1/3)
    if mu > mu_c:
        return None, None
    if mu == mu_c:
        return xm, xm

    def root(left, right, positive_at_left):
        for _ in range(70):
            mid = (left+right)/2
            if (speed2(mid, mu, alpha) > 0) == positive_at_left:
                left = mid
            else:
                right = mid
        return (left + right) / 2

    # At a turning point both static functions are nonnegative.
    return mu if mu == mu_s else root(mu, xm, True), root(xm, 1., False)


def scenarios():
    mu_s, mu_c, y = thresholds()
    for name, mu in [('low', .5), ('horizon', mu_s), ('split', .74),
                     ('critical', mu_c), ('high', .85)]:
        xs = mu if name == 'horizon' else (mu/2)**(1/3)
        xm = (mu*y)**(1/3)
        yield (name, 1., mu, xs, xm, *turning(mu), mu_s, mu_c,
               (mu/mu_c)**(2/3) - 1)


def grid(start, end, events=(), n=96):
    points = {start, end, *(start + i*(end-start)/n for i in range(1, n))}
    return sorted(points.union(q for q in events if start < q < end))


def timed(points, integrand):
    """Composite Simpson in a regular parameter, cumulative dimensionless proper time."""
    time = 0.
    yield time, points[0]
    for a, b in zip(points, points[1:]):
        h = (b-a)/32
        time += h/3 * fsum((1 if j in (0, 32) else 4 if j%2 else 2)
                           * integrand(a+h*j) for j in range(33))
        yield time, b


def reflect(half):
    return [(-t, x, -v) for t, x, v in reversed(half[1:])] + half


def paths(row):
    """Illustrations for alpha=1. Endpoints of displayed curves are numerical cutoffs."""
    name, alpha, mu, xs, xm, lo, hi, _, _, _ = row
    assert alpha == 1
    events = (xs, mu, xm, 1.)
    if name in ('low', 'horizon', 'split'):
        for branch, turn, end, orientation in [('small', lo, .30, -1),
                                                ('large', hi, 2., 1)]:
            # x = turn +/- q^2. Factor U(x)-U(turn) for regularity at the turn.
            def radial(q):
                x = turn + orientation*q*q
                ratio = orientation*(x + turn)*(1 - mu**2*(x*x + turn**2)
                                                   / (4*x**4 * turn**4))
                return x, sqrt(ratio)

            positions = [sqrt(orientation*(x-turn)) for x in events
                         if orientation*(x-turn) > 0]
            qs = grid(0., sqrt(abs(end-turn)), positions)
            half = []
            for t, q in timed(qs, lambda q: 2/radial(q)[1]):
                x, scale = radial(q)
                half.append((t, x, orientation*q*scale))
            yield branch, reflect(half)
    elif name == 'critical':
        # U = (x^2-2/3)^2 (x^2+1/3) / x^4. Uniform spacing in log distance.
        for section, end, side in [('inner', .30, -1), ('outer', 2., 1)]:
            def dt(q):
                x = xm + side*exp(q)
                return x*x / ((x+xm)*sqrt(x*x + 1/3))

            qs = grid(log(.001), log(abs(end-xm)),
                      [log(abs(x-xm)) for x in events if side*(x-xm)>0])
            away = []
            for t, q in timed(qs, dt):
                x = xm + side*exp(q)
                away.append((side*t, x, exp(q)/dt(q)))
            upward = sorted(away)
            yield section+'_up', upward
            yield section+'_down', [(-t, x, -v) for t, x, v in reversed(upward)]
        yield 'static', [(t, xm, 0.) for t in (-2., 0., 2.)]
    else:
        points = grid(.30, 2., events, n=192)
        upward = [(t, x, sqrt(speed2(x, mu)))
                  for t, x in timed(points, lambda x: 1/sqrt(speed2(x, mu)))]
        yield 'up', upward
        yield 'down', [(-t, x, -v) for t, x, v in reversed(upward)]


def samples(row):
    name, alpha, mu, xs = row[:4]
    for branch, path in paths(row):
        for t, x, v in path:
            if abs(x-xs) < 1e-14:
                x = xs
                bi, bo = alpha*x, 0.
            else:
                bi, bo = signs(x, mu, alpha)
            theta = [2*(v+q)/x for q in (bi, -bi, bo, -bo)]
            yield (name, branch, t, x, v, bi, bo,
                   *(q if abs(q) > 1e-13 else 0. for q in theta))


def write(suffix, header, rows):
    with (DATA / ('bubble-branch'+suffix+'.csv')).open('w', newline='') as f:
        writer = csv.writer(f, lineterminator='\n')
        writer.writerow(header)
        for row in rows:
            writer.writerow(format(v, '.15g') if isinstance(v, float) else v for v in row)


if __name__ == '__main__':
    write('', SUMMARY, scenarios())
    write('-paths', PATH, (entry for row in scenarios() for entry in samples(row)))
