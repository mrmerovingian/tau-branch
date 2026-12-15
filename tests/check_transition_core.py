"""Independent checks of the spherical interface in notes/transition-core.md."""
from fractions import Fraction as F
from itertools import product
from math import exp, log


def checked_rows(H, theta, c, radius, speed):
    """Eliminate the geometric derivatives directly from the EMT and compare
    the resulting scalar symbol on the four coordinate derivative vectors.
    8 pi G=1, P=n(phi)=1, Q=e(phi)=0, G_X=2(H-theta).
    """
    h = H*radius
    f = 2*(H-theta)
    for j in range(4):
        pt, px, qt, qx = (F(i == j) for i in range(4))
        nn = pt+h*px
        ne = px
        # Orbital stress variation for the Hessian part of the first jet.
        # Form it using the expanded tensor, without the reduced formula.
        def stress(ee):
            trace = -nn+ee
            xn, xe = nn, ne
            p = -f*xn
            rho = -p-f*trace-2*f*xn
            flux = -f*xe
            return rho, flux

        # e(P)-b Q and e(Q)-b P give ne=px and ee=qx-b.
        rho, flux = stress(qx)
        coeff = 2*H-(stress(qx-1)[0]-rho)
        assert coeff == 2*theta
        db, da = rho/coeff, flux/(2*H)
        ee = qx-db
        assert stress(ee) == (2*H*db, 2*H*da)
        compatibility = qt+h*qx-da-ne
        reduced = nn-c*c*ee
        assert compatibility == qt+h*qx-theta/H*px
        assert reduced == pt+h*px-c*c*H/theta*qx
        assert h != 0
    # Moving interface x = radius(t), with dx/dt = speed.
    diag = h-speed
    det = diag**2-(-c*c*H/theta)*(-theta/H)
    assert det == (diag-c)*(diag+c)
    assert (det == 0) == (abs(speed-h) == c)
    if speed == h:
        assert det == -c*c and diag**2-1 == -1


def limits():
    r, end, duration = F(3, 5), F(4, 5), F(59, 50)
    # A rational enclosure for exp(1.18) bounds the reachable radii.
    term = low = F(1)
    for i in range(1, 19):
        term *= duration/i
        low += term
    high = low+term*duration/(19-duration)
    assert F(32543, 10000) < low < high < F(32544, 10000)
    for c, waves in product((F(1, 2), F(1, 4)), (False, True)):
        weight = (1-r)/(1-end) if waves else F(1)
        required = (end-c)/(r-c)*weight
        reaches = not (waves and c == F(1, 2))
        assert (required < low) == reaches
        assert (required > high) == (not reaches)

        def radius(e):
            z = (r-c)*e
            return (z+c*(1-r))/(z+1-r) if waves else c+z
        assert (radius(low) > end) == reaches
        assert (radius(high) < end) == (not reaches)
        print(f'c={float(c)}, light fields={waves}, time required={log(required):.9f}, '
              f'limiting radius={radius(exp(duration)):.9f}')
    assert end**3 == F(64, 125) < 1


def main():
    rows = 0
    for H, theta, c, radius in product((F(-1), F(-5, 4), F(2, 7)),
                                       (F(1, 120), F(1, 8), F(2)),
                                       (F(1, 2), F(1, 4)),
                                       (F(3, 5), F(7, 10), F(4, 5))):
        for v in (F(0), H*radius, H*radius+c, H*radius-c):
            checked_rows(H, theta, c, radius, v)
            rows += 1
    print(f'Rational principal-symbol checks passed for {rows} parameter sets.')
    limits()


if __name__ == '__main__':
    main()
