"""Cubic inner horizon. Rational stress bounds and a static mass scan."""
import csv
from decimal import Decimal as D, localcontext
from fractions import Fraction as Q
from math import comb
from pathlib import Path

OUT = Path(__file__).resolve().parents[1] / 'data' / 'degenerate.csv'
K = Q(213, 100)


class Interval:
    """Closed rational intervals. Division is only by a positive denominator."""
    def __init__(self, lo, hi=None):
        self.lo = Q(lo)
        self.hi = self.lo if hi is None else Q(hi)
        assert self.lo <= self.hi

    def __add__(self, y):
        y = interval(y)
        return Interval(self.lo+y.lo, self.hi+y.hi)

    __radd__ = __add__

    def __neg__(self):
        return Interval(-self.hi, -self.lo)

    def __sub__(self, y):
        return self + (-interval(y))

    def __mul__(self, y):
        y = interval(y)
        p = [x*z for x in (self.lo, self.hi) for z in (y.lo, y.hi)]
        return Interval(min(p), max(p))

    __rmul__ = __mul__

    def __truediv__(self, y):
        y = interval(y)
        assert y.lo > 0
        return self * Interval(1/y.hi, 1/y.lo)

    def __pow__(self, n):
        assert n >= 0
        return self*(self**(n-1)) if n else Interval(1)


def interval(x):
    return x if isinstance(x, Interval) else Interval(x)


# Polynomials are coefficient lists in increasing powers of t=1/r.
def mul(*factors):
    a = [Interval(1)]
    for b in factors:
        out = [Interval(0)] * (len(a)+len(b)-1)
        for i, x in enumerate(a):
            for j, y in enumerate(b):
                out[i+j] += x*y
        a = out
    return a


def add(a, b):
    out = [Interval(0)] * max(len(a), len(b))
    for f in (a, b):
        for i, x in enumerate(f):
            out[i] += x
    return out


def diff(f):
    return [(i+1)*c for i, c in enumerate(f[1:])]


def split(b):
    """de Casteljau subdivision of Bernstein coefficients at the midpoint."""
    left, right = [b[0]], [b[-1]]
    while len(b) > 1:
        b = [(x+y)/2 for x, y in zip(b, b[1:])]
        left.append(b[0])
        right.append(b[-1])
    return left, right[::-1]


def lower_bound(f):
    n = len(f)-1
    b = [sum(f[k]*Q(comb(i, k), comb(n, k)) for k in range(i+1)) for i in range(n+1)]
    pieces = [b]
    for _ in range(3):
        pieces = [half for piece in pieces for half in split(piece)]
    return min(x.lo for piece in pieces for x in piece)


def certificate():
    a = Interval('1.504358628585804', '1.504358628585805')
    b = Interval('1.683907560042797', '1.683907560042798')
    f = lambda r: r**4-K*r**3+K
    assert f(a.lo) > 0 > f(a.hi) and f(b.lo) < 0 < f(b.hi)
    assert 1 < a.hi < 3*K/4 < b.lo
    # f_3(a+x) = -C x^3 + O(x^4). The denominator at a equals 1/25.
    cubic = (Interval(4)-a**3)*25*K/a**5
    assert Q('4.11566') < cubic.lo <= cubic.hi < Q('4.11567')
    c = a**6 / (25*(a-1)**2)
    p = [1, -2*a, a*a]
    q = add(p, [0]*6+[c, -2*c, c])
    # f_3 = 1 - K t + t^4 N/Q. First and second derivatives of N/Q.
    n = add(mul([K], p), mul([0, 0, -c, 2*c, -c], [1, -K]))
    h = add(mul(diff(n), q), mul([-1], n, diff(q)))
    j = add(mul(diff(h), q), mul([-2], h, diff(q)))
    # X, Y = 16 pi r^6 Q^3 times mu, mu+p_t respectively.
    x = mul([2], q, add(mul([3], n, q), [0]+h))
    y = add(mul([2], q, add(mul([9], n, q), [0]+mul([5], h))), [0, 0]+j)
    bx, by = lower_bound(x), lower_bound(y)
    assert bx > Q(5, 100000) and by > Q(1, 100000)

    def stress(t):
        value = lambda poly: sum(v*t**i for i, v in enumerate(poly))
        factor = Interval(t**4)/(2*value(q)**3)
        return value(x)*factor, value(add(y, mul([-1], x)))*factor

    strong = stress(Q(13, 20))
    dominant = stress(Q(7, 10))
    assert strong[1].hi < 0 and dominant[0].hi < dominant[1].lo
    return a, b, cubic, bx, by, strong, dominant


def root(f, lo, hi):
    if f(lo) < 0:
        lo, hi = hi, lo
    assert f(lo) > 0 > f(hi)
    for _ in range(150):
        mid = (lo+hi)/2
        if f(mid) > 0:
            lo = mid
        else:
            hi = mid
    return (lo+hi)/2


def mass_scan():
    """The stress law is fixed. Only the coefficient of 1/r is shifted."""
    with localcontext() as ctx:
        ctx.prec = 55
        k = D(K.numerator)/K.denominator
        f0 = lambda r: 1-k/r+k/r**4
        a = root(f0, D(1), D('1.59'))
        b = root(f0, D('1.59'), D(3))
        c = a**6/(25*(a-1)**2)
        cubic = 25*k*(4-a**3)/a**5

        def metric(r, dm):
            x = (r-a)**2
            w = c*(r-1)**2/r**6
            dw = 2*c*(r-1)*(3-2*r)/r**7
            ratio = x/(x+w)
            dratio = (2*(r-a)*w-x*dw)/(x+w)**2
            value = f0(r)*ratio-2*dm/r
            slope = k*(r**3-4)*ratio/r**5+f0(r)*dratio+2*dm/r**2
            return value, slope

        rows = []
        for dm in [D(0)] + [D(10)**i for i in range(-15, -2)]:
            lapse = lambda r: metric(r, dm)[0]
            inner = root(lapse, D(1), a) if dm else a
            outer = root(lapse, b, D(3)) if dm else b
            g = -metric(inner, dm)[1]/2 if dm else D(0)
            x = (2*dm/(a*cubic))**(D(1)/3) if dm else D(0)
            rows.append(dict(delta_M=dm, r_minus=inner, r_plus=outer,
                             shift_minus=inner-a if dm else D(0),
                             shift_asymptotic=-x, g_minus=g,
                             g_asymptotic=3*cubic*x*x/2 if dm else D(0),
                             g_plus=metric(outer, dm)[1]/2, redshift_time=1/g if dm else ''))
        return rows


if __name__ == '__main__':
    result = certificate()
    print('Bernstein lower bounds', float(result[3]), float(result[4]))
    rows = mass_scan()
    with OUT.open('w', encoding='utf-8', newline='') as file:
        writer = csv.DictWriter(file, rows[0].keys(), lineterminator='\n')
        writer.writeheader()
        for row in rows:
            writer.writerow({k: format(x, '.18g') if x != '' else x for k, x in row.items()})
