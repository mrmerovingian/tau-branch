"""Rational cone and travel-time margins in the receiver construction.

Inputs: T in (.717,.854) and the angle convention from check_parent_bounds,
the R0, P0 enclosure of check_walldata, and the exterior threshold R_c from
writer-exterior. Small-data estimates of the spacetime are analytic hypotheses.
"""
from fractions import Fraction as F
from check_parent_bounds import cos, sin
from check_walldata import R0, P0


def late():
    v, c = F("1.002"), F("1.1895")
    xi, shift, h = F("1.18"), F(".20"), F(1, 4096)
    dmin, dmax = F(".717")+shift, F(".854")+shift
    # For a tube of initial positions, propagate the farthest ray to T,
    # then intersect its full backward cone with Sigma.
    width, lookback = F(".002"), F(".005")
    assert xi+(v-1)*dmax+width+v*lookback == F("1.189118") < c < F("1.19")
    assert xi-dmax-width > 0
    assert F(".717")-lookback > F(".60")
    assert 0 < h < F("1.25")*h < F("1.5")*h < lookback
    # The spacelike terminal ball is nonempty. The center of the receiving
    # tube lies strictly inside its radial boundary even at maximal d.
    assert c-v*dmax > F(".133")
    assert c-v*dmin < F(".271")
    assert c-xi-(v-1)*dmax > F(".00739")
    # Two comoving points on the same radial meridian at eta=T-h.
    assert 2*v*h < F(".002") and F(".001") < width


def early():
    v, c, b = F("1.002"), F("1.1895"), F("1.20")
    r0, p0 = R0[0], P0[1]
    rb = r0/F("1.01")
    ri_upper = sin(b)[1]/rb
    ri_lower = sin(b)[0]*F("1.01")/R0[1]
    assert F(".896") < ri_lower < ri_upper < F(".8961")
    # The early x coordinate is arclength on the background cut.
    assert (c-b)/ri_upper < F("-.0117")
    assert sin(c)[1]/ri_lower < F("1.04")
    assert F("1.04") < F("1.05") < F("1.062")
    # Up to R0, R^2-r_b^2 >= 0 and R^2-r_b^3/R <= 3/2 (R^2-r_b^2).
    # Consequently Gamma^2 <= cos^2 b if 3(e_i-E_i)/2 < r_i^2.
    assert F(".01")*ri_upper**6/2 < ri_lower**2
    assert F(".01")*rb/cos(b)[1] > F(".0287")
    # From R0 up to R_c, Gamma^2=1-M/R. Monotonicity of M on Sigma.
    rc = F("1.062")
    assert r0*(1-p0**2) > F(".975")
    assert 1-F(".975")/rc < F(".287")**2
    assert (rc-R0[1])/F(".287") > F(".0399")
    assert F(".0287")+F(".0399") == F(".0686")
    assert F(".0686")+F(".0117") > 2*v*F(".040")
    # The plateau t_p of the actual writing surface lies before this cut.
    # x(1.073)>x(1.062) and a_i=(1.18-1.20)/r_i.
    assert (F(".0686")+F(".02")/ri_upper)/2 > F(".045")


if __name__ == "__main__":
    late()
    early()
    print("Independent receiver: protected tube, causal separation and t > 0.040 verified")
