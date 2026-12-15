"""Rational certificate for the single-pulse Einstein constraint in sign-data.md."""

from fractions import Fraction as Q
from math import factorial


M0, H2 = Q(3, 7), Q(1, 7)
UNIT, WORK, DEG, N = 10**18, 10**60, 220, 8192


def f(r):
    return 1 - 2 * M0 / r - H2 * r**2


def fp(r):
    return 2 * M0 / r**2 - 2 * H2 * r


def g(r):
    return r * (1 - H2 * r**2) / 2


def dp(r):
    return (1 - 3 * H2 * r**2) * f(r) / 20  # dP/du, u=10*x0


def bump(i, n):
    """Return UNIT*b(i/n) with absolute error <2 scaled units."""
    a, d = i * i, n * n - i * i
    if a >= 48 * d:
        return 0
    # A lower approximation to exp(a/d). Floor each Horner step.
    t = WORK
    for j in range(DEG, 0, -1):
        t = WORK + (a * t) // (j * d)
    return (UNIT * WORK) // t


def integrals(u, powers):
    """Enclosures of int_0^u b^c by composite Simpson with positive weights."""
    assert 0 < u <= 1 and N % 2 == 0
    vals = [bump(i * u.numerator, N * u.denominator) for i in range(N + 1)]
    out = []
    for c in powers:
        assert c in (1, 2)
        # t=(1-u^2)^(-1), |(exp(c-ct))''''| <= exp(c-ct) times
        # 16 c^4 t^8 + 240 c^3 t^7 + 876 c^2 t^6 + 696 c t^5.
        d4 = Q(11, 4)**c * sum(k * c**(s - 4) * Q(10 * s, 27 * c)**s
                               for s, k in ((8, 16), (7, 240), (6, 876), (5, 696)))
        err = d4 * u**5 / (180 * N**4) + 2 * c * u / UNIT
        total = sum((1 if i in (0, N) else 4 if i % 2 else 2) * v**c
                    for i, v in enumerate(vals))
        mid = total * u / (3 * N * UNIT**c)
        out.append((mid - err, mid + err))
    return out


def x0(r):
    """Enclose the tortoise coordinate by truncating the atanh series."""
    mid = err = Q(0)
    for a, z in ((Q(7, 4), 2 * (r - 1)), (-Q(14, 5), 2 * (2 - r)),
                 (Q(21, 20), 2 * (r + 3) / 9)):
        t = (z - 1) / (z + 1)
        assert abs(t) < Q(1, 80)
        mid += 2 * a * sum(t**j / j for j in range(1, 13, 2))
        err += 2 * abs(a) * abs(t)**13 / (13 * (1 - t**2))
    return mid - err, mid + err


def radius(u):
    left, right = Q("1.489"), Q("1.511")
    assert 10 * x0(left)[1] < u < 10 * x0(right)[0]
    for _ in range(40):
        mid = (left + right) / 2
        lo, hi = x0(mid)
        if 10 * hi < u:
            left = mid
        else:
            assert 10 * lo > u
            right = mid
    return left, right


def main():
    # The exponential series through 4, then a geometric tail.
    e4 = sum(Q(1, factorial(j)) for j in range(5))
    assert Q(27, 10) < e4 < e4 + Q(6, 5 * factorial(5)) < Q(11, 4)
    assert Q(27, 10)**48 > UNIT
    assert Q(11, 4)**48 * (Q(48**(DEG + 1), factorial(DEG + 1))
                           + Q(1, WORK)) < Q(1, UNIT)

    # f and f' decrease, g increases. Check all constants used for uniqueness.
    a, b = Q("1.48"), Q("1.52")
    assert fp(a) < 0 and Q(".105") < f(b) < f(a) < Q(".11")
    a, b = Q("1.489"), Q("1.511")
    assert g(a) - M0 > Q(".079") and 0 < dp(b) < dp(a) < Q(".0004")
    assert (fp(b) - 6 * b * f(a) / (7 - 3 * b**2)) / 10 > -1
    assert 2 * Q(".0004") < Q(".079") / 27
    assert Q(4) * Q(3, 4) / (1 - Q(3, 4)**2)**2 > 15
    assert Q("1.48926169") < radius(-1)[0] < radius(-1)[1] < Q("1.48926170")
    r_end = radius(1)
    assert Q("1.51068731") < r_end[0] < r_end[1] < Q("1.51068732")

    half_i, half_j = integrals(Q(1), (1, 2))
    il, ih = (2 * t for t in half_i)
    jl, jh = (2 * t for t in half_j)
    cl, ch = 10 * jl / ih**2, 10 * jh / il**2
    assert Q("1.20690032243") < il <= ih < Q("1.20690032245")
    assert Q(".98338081291") < jl <= jh < Q(".98338081292")
    assert Q("6.7511681300") < cl <= ch < Q("6.7511681302")

    bounds = []
    for u, sign in ((Q(".8740762598"), -1), (Q(".8740762601"), 1)):
        rl, rh = radius(u)
        assert Q("1.5093446330") < rl <= rh < Q("1.5093446331")
        pl, ph = g(rl) - M0, g(rh) - M0
        k0, k1 = integrals(u, (2,))[0]
        kl, kh = jl / 2 + k0, jh / 2 + k1
        val = Q(bump(u.numerator, u.denominator), UNIT)
        bl, bh = val - Q(2, UNIT), val + Q(2, UNIT)
        assert bl > 0
        lo, hi = dp(rh) * kl - ph * bh**2, dp(rl) * kh - pl * bl**2
        assert (hi < 0 if sign == -1 else lo > 0)
        bounds.append((pl, ph, kl, kh))

    # P and K increase, so bracket their ratio on the whole short interval.
    al = il**2 * bounds[0][0] / (10 * bounds[1][3])
    ah = ih**2 * bounds[1][1] / (10 * bounds[0][2])
    assert Q(".1091947556")**2 < al <= ah < Q(".1091947558")**2
    assert 1 - Q(".1")**2 / al > Q(".16")
    assert Q(".10920402")**2 < (g(r_end[0]) - M0) / ch
    assert (g(r_end[1]) - M0) / cl < Q(".10920404")**2
    assert M0 + ch * ah < g(r_end[0])
    # Right-hand vacuum roots for A=0.1, checked by opposite signs.
    ml, mh = M0 + cl / 100, M0 + ch / 100
    assert g(Q("1.32291357")) < ml <= mh < g(Q("1.32291358"))
    assert g(Q("1.72337545")) < ml <= mh < g(Q("1.72337544"))
    print("sign-data: constraints and bounds OK; 0.1091947556 < A* < 0.1091947558")


if __name__ == "__main__":
    main()
