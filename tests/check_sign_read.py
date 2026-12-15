"""Independent checks of the background clocks and the trapped-region barrier."""
from fractions import Fraction as F
from itertools import product
from math import fsum, pi, sqrt


def f(r):
    return 1 - F(6, 7) / r - r*r / 7


def check_clocks():
    # Direct integration of dx/dr = 1/f, with no logarithmic inversion.
    def integrate(fun, start, end, n):
        step = (end - start) / n
        return step * fsum(fun(start + (j + 0.5) * step) for j in range(n))

    for energy, horizon, radius, x_ref, clock in (
        (4, 1, 1.518265387473127, 0.171243399763, 0.129890494140),
        (64, 2, 1.479837775293316, -0.187436502845, 0.008127602179),
    ):
        def w(r):
            return sqrt(energy**2 - float(f(r)))

        def delay(r):
            return 1 / (w(r) * (energy + w(r)))

        # The intrinsic proof uses exact integral definitions. The decimal
        # representatives are checked by midpoint quadrature and refinement.
        for n in (512, 4096):
            x = integrate(lambda r: 1 / float(f(r)), 1.5, radius, n)
            dt = abs(integrate(lambda r: 1 / w(r), radius, horizon, n))
            shift = abs(integrate(delay, radius, horizon, n))
            tolerance = 3e-10 if n == 512 else 1e-11
            assert abs(x - x_ref) < tolerance
            assert abs(dt - clock) < tolerance
            assert abs((x if horizon == 1 else -x) + shift - 3/16) < tolerance
        print(f"E={energy}, R={radius:.10f}, x={x:.10f}, tau={dt:.10f}")


def check_windows():
    peak, d, beta = F(3, 16), F(1, 8), F(94, 103)
    assert peak - F(1, 3 * 7) > d
    assert -peak + F(1, 63 * 127) < -d

    # Inward. In 32/33 <= r <= 1, 4 <= sqrt(16-f) < 5.
    rb = F(32, 33)
    assert 15 + F(6, 7) / rb + F(1, 7) < 25
    assert 1 - F(5, 256) > rb
    assert 1 - F(4, 512) == F(127, 128)
    assert d < peak and peak + F(1, 256 * 8) < 2*d
    assert (rb + 3) / (128 * 7) > F(1, 256)
    assert beta > F(9, 10)

    # Outward. a^2 H^2 = 585, total u shift <= 1/(aH).
    assert F(64**2 - 1, 7) == 585 and 585 * (2*d - peak)**2 > 1
    assert 2 + F(64, 256) == F(9, 4)
    assert 64**2 + F(3**2, 7) < 65**2 and 2 + F(65, 128) < 3
    assert 2 + 64*2 == 130
    # Bound cosh(z), sinh(z)/z at z<=6/5 by rational series and a
    # geometric majorant from the second nonconstant term on.
    z2 = F(36, 25)
    assert F(9, 7) < z2
    cosh_max = 1 + z2 / 2 + (z2**2 / 24) / (1 - z2 / 30)
    sinh_over_z = 1 + z2 / 6 + (z2**2 / 120) / (1 - z2 / 42)
    assert cosh_max < 2 and sinh_over_z < F(127, 100)
    assert 64**2 + F(4, 7) < 65**2
    assert 2*2 + 65*3*F(127, 100) < 256
    assert beta/3 > F(3, 10) and beta/256 > F(35, 10000)


def check_barrier():
    # Differentiate X=4 r exp(-2s) r_u r_v directly, using the uu and
    # angular Einstein equations. No numerical evolution or orbit fit.
    cases = 0
    for r, a, b, inv, t, phi, p in product(
            (F(1, 7), F(3, 4), F(127, 128)),
            (F(-1, 4), F(-2)), (F(-1, 2), F(-3)), (F(1, 8), F(5)),
            (F(-1), F(1, 3)), (F(-2), F(0), F(1, 5)),
            (F(-3), F(0), F(1, 7))):
        U = (3 + phi*phi) / 7
        ruu = 2*t*a - r*p**2 / 2
        ruv = (U*r*r - 1) / (4*r*inv) - a*b/r
        X = 4*r*inv*a*b
        Z = X - r**3*phi**2/21
        Xu = 4*inv*(a*a*b + r*(ruu*b + a*ruv - 2*t*a*b))
        Zu = Xu - (3*r*r*a*phi**2 + 2*r**3*phi*p) / 21
        target = (3*r*r/7 - 1 - r*X/2 * (p/a + 2*r*r*phi/(21*X))**2
                  + 2*r**5*phi**2/(441*X))
        assert Zu/a == target
        if Z >= 0:
            assert target <= 11*r*r/21 - 1 <= -F(10, 21)
        cases += 1
    assert cases == 432 and pi/2*sqrt(21/10) < 2.28
    print(f"{cases} rational checks of dZ/dr, reception margins OK")


if __name__ == "__main__":
    check_clocks()
    check_windows()
    check_barrier()
