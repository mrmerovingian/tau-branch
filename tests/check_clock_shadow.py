"""Rational certificate for notes/clock-threshold.md and notes/clock-shadow.md.

The receiver starts at the right maximum with the fixed outward rapidity
eta from clock-orbits.md. In the exterior vacuum, 2*kappa_c*Delta = F
is the signed separation, in retarded labels, of its limiting endpoint
and the leading null front. F<=0 excludes arrival at any finite time.

This test checks the constants in the analytic monotonicity proof. It
brackets the unique zero and evaluates Delta at two specified amplitudes.
There is no sampling assumption between evaluations. Only displayed
diagnostics use floating point. Run python3 -B tests/check_clock_shadow.py.
"""

from fractions import Fraction as Q

from check_sign_data import M0, g, integrals, radius


def small_log(x):
    """Enclose ln x for 1<=x<=2 by the odd series for 2*atanh(t)."""
    assert 1 <= x <= 2
    t = (x - 1) / (x + 1)
    lower = 2 * sum(t**j / j for j in range(1, 49, 2))
    return lower, lower + 2*t**49 / (49 * (1 - t*t))


LOG2 = small_log(Q(2))


def log_bounds(x):
    """Reduce by powers of 2, keeping the correct orientation for x<1."""
    assert x > 0
    k = 0
    while x < 1:
        x *= 2
        k -= 1
    while x > 2:
        x /= 2
        k += 1
    lo, hi = small_log(x)
    return lo + min(k*y for y in LOG2), hi + max(k*y for y in LOG2)


def inputs():
    # Reuse the rational 8192-panel Simpson error enclosures, not rounded
    # values. e=x0^{-1}(.1) and C=10J/I^2 are independent of the amplitude.
    half_i, half_j = integrals(Q(1), (1, 2))
    il, ih = (2*x for x in half_i)
    jl, jh = (2*x for x in half_j)
    coeff = 10*jl / ih**2, 10*jh / il**2
    edge = radius(1)
    # eta=-(5/28)*x0(5)=(14 ln(3)-19 ln(2))/16.
    eta = tuple(x / 16 for x in log_bounds(Q(3**14, 2**19)))
    assert Q("6.7511681300") < coeff[0] < coeff[1] < Q("6.7511681302")
    assert Q("1.5106873100983") < edge[0] < edge[1] < Q("1.5106873100984")
    assert Q(".13817347566966092") < eta[0] < eta[1] < Q(".13817347566966093")
    # A* < .1091947558 by check_sign_data.py. Even this upper endpoint
    # gives two simple roots with b<e<c. A* itself is not an allowed launch.
    m_upper = M0 + coeff[1] * Q(".1091947558")**2
    assert m_upper < g(edge[0]) < g(Q("1.52"))
    assert m_upper < g(Q("1.53"))
    return coeff, edge, eta


def root(mass, small):
    """Enclose b or c by monotonicity of g(r)=r*(1-r^2/7)/2."""
    lo, hi = (Q(1), Q("1.52")) if small else (Q("1.53"), Q(2))
    direction = 1 if small else -1
    assert direction*(g(lo) - mass) <= 0 <= direction*(g(hi) - mass)
    for _ in range(70):
        mid = (lo + hi) / 2
        if direction*(g(mid) - mass) < 0:
            lo = mid
        else:
            hi = mid
    return lo, hi


def weight(y):
    return y * (y + 2) / (2*y + 1)


def normalized(mass, constants):
    _, (el, eh), (etal, etah) = constants
    bl, bh = root(mass, True)
    cl, ch = root(mass, False)
    assert 1 <= bl <= bh < el < eh < cl <= ch <= 2
    # F=ln((e-b)/(c-e)) + (1-L)*ln((e+b+c)/(e-b)) - 2*eta.
    # All ratios below are positive, and the second logarithm is positive.
    ll = weight(bl/ch)
    lh = weight(bh/cl)
    assert 0 < ll <= lh < 1
    hl = log_bounds((el+bl+cl)/(eh-bl))[0]
    hh = log_bounds((eh+bh+ch)/(el-bh))[1]
    assert 2 < hl <= hh
    fl = log_bounds((el-bh)/(ch-el))[0] + (1-lh)*hl - 2*etah
    fh = log_bounds((eh-bl)/(cl-eh))[1] + (1-ll)*hh - 2*etal
    scale_lo, scale_hi = (1 / (3*c/7 - 1/c) for c in (ch, cl))
    assert 0 < scale_lo <= scale_hi and fl <= fh
    return fl, fh, scale_lo, scale_hi


def delta(amplitude, constants):
    # F decreases as M increases. Evaluate its endpoint bounds separately
    # to keep b and c tied to the SAME mass. The scale 1/(2*kappa_c)
    # increases as c decreases. Delta=F/(2*kappa_c) may have either sign.
    ml, mh = (M0 + k*amplitude**2 for k in constants[0])
    fl, _, _, scale_hi = normalized(mh, constants)
    _, fh, scale_lo, _ = normalized(ml, constants)
    assert fl <= fh and 0 < scale_lo <= scale_hi
    results = [x*y for x in (fl, fh) for y in (scale_lo, scale_hi)]
    return min(results), max(results)


def check_derivative():
    # See clock-threshold.md for the analytic reduction. D=c-b,
    # D^2=28-3(b+c)^2. Only when 2e>b+c can the second term be positive.
    eps, gap, width = Q(".022"), Q(".37"), Q(".77")
    assert 2*Q("1.511") - 3 == eps
    assert 28 - 3*(3 + eps)**2 > width**2
    assert (width-eps)/2 > gap and 2*width/(width-eps) < Q("2.1")
    # c>1.5, 2b+c>=4 and b+2c>=4.5. H>2 since exp(1)<11/4.
    assert Q(7, 3) > Q("1.5")**2
    assert 28 - 3*2**2 == 4**2 and 28 - 3*Q(7, 3) > Q("4.5")**2
    assert Q("4.5")/Q(".511") > Q(11, 4)**2
    # L' >= (2/3)*(1+1/2*4/5)/2. The final bound holds on BOTH cases.
    lp = Q(2, 3) * (1 + Q(1, 2)*Q(4, 5)) / 2
    bound = (7*Q("2.1") / (Q("1.5")*4*Q("4.5"))
             + eps/gap**2 + Q(".2")/Q("4.5") - 2*lp)
    assert lp == Q(7, 15) and bound < Q("-.18")
    print(f"dF/db upper estimate {float(bound):.10f} < -0.18")


def main():
    check_derivative()
    constants = inputs()
    for a, lower, upper in (
        (".100", ".7310696274", ".7310696277"),
        (".105", "-.7328404476", "-.7328404471"),
        (".103424288620", "0", ".000000001"),
        (".103424288621", "-.000000001", "0"),
    ):
        lo, hi = delta(Q(a), constants)
        assert Q(lower) < lo <= hi < Q(upper), (a, float(lo), float(hi))
        print(f"A={a}: {lower} < Delta < {upper}")
    print("Unique crossing: .103424288620 < A_sh < .103424288621")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O.")
    main()
