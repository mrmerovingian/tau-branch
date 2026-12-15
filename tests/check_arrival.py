"""Bounds at the first central arrival, and a numerical check at beta=1, A=0.

All sign bounds are rational and use the cap and crest estimates in the text.
The separate homogeneous calculation checks the normalization of the null label.
"""
from fractions import Fraction as F
from math import cos, sin, sqrt

from check_parent_bounds import cos as cos_bounds, sin as sin_bounds, tan as tan_bounds
from check_past import extrap, table
from check_precursor import state


def bounds():
    b, d = F("1.20"), F(".001")
    assert F("1.13") + 2 * F(1, 512) < b
    assert (1 + 3*d) * sin_bounds(b)[1] < 1
    assert 3*d < F(".009")
    assert tan_bounds(b)[0] > 2
    # xi_delta > b+2 delta; compare the largest coordinate speed to it.
    assert (b + d/2) / 10 + F(1, 2) < 2
    assert b / (10 - d) < F(1, 4)
    assert b + d/2 < F("1.25")

    # z_c in (-.225,-.193), z_s >= -1, H<0 on the plateau.
    assert F(".86")**2 - F(".01")/3 > F(".73")
    assert F(".73") * cos_bounds(b + F(".225"))[0]**2 > F(".12")**2
    assert 6 * F(".00124") * F(".12")**6 > F(".000148")**2
    # Gamma_b + H_i R_b > 0. J^{-1} = r_arr/r_i > .12 at A=0.
    assert sin_bounds(b)[0] > F(".93")
    assert F(".1414")**2 < F(".02")
    assert 1 - tan_bounds(F(".222"))[1]*tan_bounds(b)[1] > F(".41")
    assert F(".93") * F(".1414") * F(".86")**3 * F(".41") > F(".034")
    assert F(".034") * F(".12") > F(".004")
    assert 2 * F(".000148") * F(".034") * F(".12")**2 > F("1.4e-7")


def homogeneous(n):
    b = 1.20
    row = table("parent")[0]
    ri, hi = row["r"], row["H"]
    vi = sqrt(.02) * ri**3
    rb, gamma = sin(b) / ri, cos(b)
    coeff = rb * vi * (1 + hi * rb / gamma)
    e = ri**2 + hi**2 - vi**2 / 6
    sc, rc, hc, _, q, _, margin = state((ri, hi), 1., n)
    assert sc < .0021 and hc < 0 and margin > 0
    k = q / rc**4

    def friedmann(s, y):
        r = y[0]
        return -sqrt(e - r*r + k*r**6), 1/r

    def evolve(label):
        # Label = initial arclength measured from the rim, not the polar angle.
        return extrap(friedmann, sc, (rc, 0.), b + ri*label - sc, 4*n)

    r, _ = evolve(0.)
    j = ri / r
    v = sqrt(6*k) * r**3
    step = .0001
    times = [evolve(i*step)[1] for i in (-2, -1, 1, 2)]
    dj = (times[0] - 8*times[1] + 8*times[2] - times[3]) / (12*step)
    assert abs(dj - j) < 2.e-8
    return r, j, v, coeff/j, 2*v*coeff/j**2, .009*rb/gamma


def main():
    bounds()
    coarse, fine = homogeneous(80), homogeneous(160)
    expected = (.14390711253, 6.22675525700, .00041550454511,
                .00744131228, 9.93101204e-7, .02583420014)
    for lo, hi, ref in zip(coarse, fine, expected):
        assert abs(lo/hi - 1) < 1.e-9
        assert abs(hi/ref - 1) < 1.e-9
    print("Arrival bounds OK. A=0: r, J, v, psi/h, Ricci/h', kappa =", *fine)


if __name__ == "__main__":
    main()
