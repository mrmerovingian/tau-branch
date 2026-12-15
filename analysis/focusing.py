"""Null convergence on the homogeneous background. Units: a_min = 8 pi G = 1."""
import csv
from math import cos, exp, sin, sqrt
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
ELL = 1 / 512
PHASE = 1.18 - 3 * ELL / 32
HEADER = 'eta r H xi R minus plus p lambda Tkk cost negative positive'.split()


def step(x):
    if x <= 0 or x >= 1:
        return float(x >= 1), 0.
    z = exp(-abs(1 / x - 1 / (1 - x)))
    return ((z if x < .5 else 1) / (1 + z),
            z * (x**-2 + (1 - x)**-2) / (1 + z)**2)


def profile(t):
    """Each open ramp is disjoint, including the ramps in the contracting arm."""
    if -.14 < t < -.04:
        if t <= -.12:
            s, d = step((t + .14) * 50)
            return 1.1 * s, 55 * d
        s, d = step((-.04 - t) * 50)
        return 1.1 * s, -55 * d
    if .23 < t < .56:
        if t <= .27:
            s, d = step((t - .23) * 25)
            return -3.5 * s, -87.5 * d
        s, d = step((.56 - t) * 25)
        return -3.5 * s, 87.5 * d
    return 0., 0.


def rhs(t, state):
    r, b = state[:2]
    c, dc = profile(t)
    kinetic = .01 * r**4
    flux = 2 * r*r * (kinetic + dc + c*c)
    return c*r - b, r*(1 - kinetic) - c*b, 1/(r*r), max(-flux, 0.), max(flux, 0.)


def advance(t, state, h):
    def shift(k, step_size):
        return tuple(x + step_size*y for x, y in zip(state, k))

    f = rhs(t, state)
    g = rhs(t+h/2, shift(f, h/2))
    k = rhs(t+h/2, shift(g, h/2))
    j = rhs(t+h, shift(k, h))
    # Resolve the kinks in the positive and negative parts of the integrand.
    if abs(h) > 1.e-8 and any(v[3] for v in (f,g,k,j)) and any(v[4] for v in (f,g,k,j)):
        mid = advance(t, state, h/2)
        return advance(t+h/2, mid, h/2)
    return tuple(x+h*(a+2*b+2*c+d)/6 for x,a,b,c,d in zip(state,f,g,k,j))


def future_time(r, b):
    """At eta=.7 the conserved E determines T without integrating through r=0."""
    energy = b*b + r*r - r**6 / 300
    n = 128
    h = r/n
    return .7 + h/3 * sum((1 if j in (0,n) else 2+2*(j%2))
                          / sqrt(energy - (j*h)**2 + (j*h)**6/300) for j in range(n+1))


def solve(n=64000):
    assert n % 1000 == 0
    zero = (1., 0., 0., 0., 0.)
    state = zero
    points = []
    for j in range(n//5):
        state = advance(-j/n, state, -1/n)
        if (j+1) % (n//1000) == 0:
            points.append((-(j+1)/n, state))
    points.reverse()
    lam0, neg0, pos0 = state[2:]
    state, end = zero, .8
    for j in range(n):
        t = j/n
        if j == 7*n//10:
            end = future_time(*state[:2]) - ELL
        if j % (n//1000) == 0:
            points.append((t, state))
        if (j+1)/n >= end:
            points.append((end, advance(t, state, end-t)))
            break
        state = advance(t, state, 1/n)
    out = []
    for t, (r,b,lam,neg,pos) in points:
        c, dc = profile(t)
        H = b - c*r
        xi = PHASE - (t+.20)
        radius = sin(xi)/r
        minus, plus = H*sin(xi) - r*cos(xi), H*sin(xi) + r*cos(xi)
        Tkk = 2*r**4 * (.01*r**4 + dc + c*c)
        out.append((t, r, H, xi, radius, minus, plus, minus/radius, lam-lam0,
                    Tkk, neg-neg0-(pos-pos0), neg-neg0, pos-pos0))
    return out


if __name__ == '__main__':
    rows = solve()
    with (ROOT / 'data' / 'affine-focusing.csv').open('w', newline='') as stream:
        table = csv.writer(stream, lineterminator='\n')
        table.writerow(HEADER)
        table.writerows(rows)
    print(len(rows), 'samples, T =', rows[-1][0]+ELL)
    for left, right in ((-.06,.27), (-.10,.45), (-.20,.60), (-.20, rows[-1][0])):
        a, b = (next(row for row in rows if row[0] == t) for t in (left, right))
        print(left, right, *(name+'='+str(b[j]-a[j]) for j,name in enumerate(HEADER) if j in (8,10,11,12)))
