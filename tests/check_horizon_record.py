"""Exact checks for the spherical test field in notes/horizon-record.md."""
from fractions import Fraction as F
from math import erf, exp, sqrt


M, H2, d = F(3, 7), F(1, 7), F(1, 8)
qb, qc, qi = F(1), F(1, 2), F(33, 32)


def f(r):
    return 1 - 2 * M / r - H2 * r**2


def effective(r):
    """Potential divided by f, directly from the massive radial equation."""
    return (2 * M / r**2 - 2 * H2 * r) / r + 2 * H2


def test_operators():
    # Check the physical wave operator on phi=lambda^j/r^(k+1), in both
    # retarded (+) and advanced (-) coordinates against transport for r phi.
    assert 27 * M**2 * H2 < 1 and f(1 / qb) == f(1 / qc) == 0
    count = 0
    for q in (F(1, 128), F(1, 4), qc, F(2, 3), qb, qi):
        r = 1 / q
        fp = 2 * M / r**2 - 2 * H2 * r
        B, Bq = H2 - q**2 + 2 * M * q**3, -2 * q + 6 * M * q**2
        assert B == -f(r) * q**2 and effective(r) == 2 * M * q**3
        for sign in (1, -1):
            for lam in (-d, 2 * d):
                for j in range(3):
                    for k in range(6):
                        phi = lam**j / r**(k + 1)
                        pr = -(k + 1) * phi / r
                        prr = -(k + 2) * pr / r
                        physical = (f(r) * prr + (2 / r * f(r) + fp) * pr
                                    - 2 * sign * j / lam * (pr + phi / r)
                                    - 2 * H2 * phi)
                        w = lam**j * q**k
                        wq, wqq = k * w / q, k * (k - 1) * w / q**2
                        reduced = (2 * sign * j / lam * wq - Bq * wq
                                   - B * wqq - 2 * M * q * w)
                        assert physical == q**3 * reduced
                        count += 1
    assert count == 432


def test_bounds():
    # Integral of V dx is the jump in -M/r^2 across the static interval.
    weight = M / (1 / qb)**2 - M / (1 / qc)**2
    static = 3 * d * weight / 2
    outside = 3 * d * M * qc**2 / 2
    inside = 3 * d * M * (qi**2 - qb**2) / 2
    assert 0 < inside < outside
    C = static + max(outside, inside)
    assert C == F(9, 112)
    loss = C / (1 - C)
    lo, hi = 1 - loss, 1 + loss
    assert (lo, hi) == (F(94, 103), F(112, 103))
    # On the shorter window the difference of two primitive profiles
    # replaces a nonnegative pulse. Its free solution may be twice as large.
    C_short = 2 * C / 3
    assert C_short == F(3, 56)
    assert 2 * C_short / (1 - C_short) == F(6, 53) < 1

    # Entire late interval lies strictly inside the black hole.
    vmax = qi
    assert 2 * M * qi + H2 < vmax**2
    assert 1 - vmax / 64 > 1 / qi
    assert d < F(3, 16) < F(3, 16) + F(1, 64) < 2 * d
    # The geodesic at fixed t stays within the expanding reception window.
    q0 = F(1, 128)
    assert H2 - q0**2 > F(1, 8) and 2 * M * q0 < 1
    assert 2 * d - 8 * q0 > d
    lower = float(lo * q0) * exp(-sqrt(H2))
    l2_bound = sqrt(float((hi * q0)**2) * sqrt(8) / 2)
    success = (1 + erf(l2_bound / (0.01 * sqrt(2)))) / 2
    assert 0.004885 < lower < 0.004886
    assert 0.010102 < l2_bound < 0.010103
    assert 0.84381 < success < 0.84382
    print(f"432 identities OK, {lo} <= response <= {hi}, "
          f"first mean >= {lower:.8f} A, success <= {success:.8f}")


if __name__ == "__main__":
    test_operators()
    test_bounds()
