"""Two front locations with the SAME total mass and receiver rapidity.

Run python3 -B tests/check_clock_split.py. All bounds are rational. The left
case is the limiting profile with the full energy in the left half. If an
additional right pulse is present, the region to the right of the LEFT
edge need no longer be vacuum. The left inequality then supplies a strict
reference margin for a separate stability argument, not a vacuum solution
through the added signal.
"""

from fractions import Fraction as Q

from check_clock_shadow import inputs, log_bounds, root, weight
from check_sign_data import M0, g, radius


def separation(edge, eta, b, c):
    """Enclose Delta at fixed edge, allowing the full root intervals.

    This uses no monotonicity claim about Delta as the amplitude changes.
    For y=b/c, L=y(y+2)/(2y+1) increases with y. Partial fractions give
      2*kappa_c*Delta = log((e-b)/(c-e))
                         + (1-L)*log((e+b+c)/(e-b)) - 2*eta.
    The expression multiplying 1-L is positive for both front locations.
    """
    el, eh = edge
    bl, bh = b
    cl, ch = c
    assert 0 < bl <= bh < el <= eh < cl <= ch
    ll, lh = weight(bl/ch), weight(bh/cl)
    hl = log_bounds((el + bl + cl)/(eh - bl))[0]
    hh = log_bounds((eh + bh + ch)/(el - bh))[1]
    assert 0 < ll <= lh < 1 and 0 < hl <= hh
    fl = log_bounds((el - bh)/(ch - el))[0] + (1 - lh)*hl - 2*eta[1]
    fh = log_bounds((eh - bl)/(cl - eh))[1] + (1 - ll)*hh - 2*eta[0]
    kl, kh = (3*z/7 - 1/z for z in c)  # 2*kappa_c increases with c.
    assert fl <= fh and 0 < kl <= kh
    products = [f/k for f in (fl, fh) for k in (kl, kh)]
    return min(products), max(products)


def bound(name, interval, low, high):
    assert Q(low) < interval[0] <= interval[1] < Q(high), name
    print(f"{low} < {name} < {high}")


def main():
    coeff, right, eta = inputs()
    left = Q(3, 2), Q(3, 2)
    # The parameter .102 fixes the squared norm of the whole record,
    # independent of how it is split between the two disjoint halves.
    mass = tuple(M0 + k*Q(".102")**2 for k in coeff)
    bound("M", mass, ".498810581796", ".498810581798")
    # b increases and c decreases with M on these two simple branches.
    b = root(mass[0], True)[0], root(mass[1], True)[1]
    c = root(mass[1], False)[0], root(mass[0], False)[1]
    bound("b", b, "1.34594753003", "1.34594753005")
    bound("c", c, "1.70217232201", "1.70217232203")

    # f_M is concave on positive radii and decreases with mass.
    # The endpoint bounds work for every nonnegative partial energy.
    lo, hi = Q("1.489"), Q("1.511")
    assert b[1] < lo < radius(-1)[0] < left[0] < right[0] <= right[1] < hi < c[0]
    assert all(2*(g(r) - mass[1])/r > Q(".01327") for r in (lo, hi))
    print("f_M > .01327 on [1.489,1.511]")

    bound("Delta_L", separation(left, eta, b, c), "-.399512159", "-.399512157")
    bound("Delta_R", separation(right, eta, b, c), ".389037846", ".389037848")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O.")
    main()
