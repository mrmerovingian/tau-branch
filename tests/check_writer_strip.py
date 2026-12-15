"""Exact rational bounds for the initial wall, past diamond and central branch.

The only imported data intervals R0, P0 are certified by check_walldata.py.
Trigonometric and exponential functions use Taylor enclosures. No numerical
trajectory or floating-point sample enters these checks.
"""
from fractions import Fraction as F

from check_parent_bounds import cos, sin, tan, halflo
from check_past_flux import exp_bounds
from check_walldata import R0, P0


def wall():
    b, left = F("1.2"), F("1.175")
    ell = F(1, 512)
    assert left < F("1.18")-ell < F("1.18")+2*ell < b
    rb0, rb1 = (r/F("1.01") for r in R0)
    ri0, ri1 = sin(b)[0]/rb1, sin(b)[1]/rb0
    assert F(".896") < ri0 < ri1 < F(".8961")
    assert F("1.02")*rb1 < F("1.061")
    # Theta_y >= .99 + 1.93 theta p and <= 1 + 2 theta p.
    # Integral of p on [.04,.14] is .088, centered at .09. For the
    # upper bound majorize exp(2 int_y^.2 p) by its secant, then integrate.
    weight = F("1.1")*(F(".06")+F(".02"))
    lo, hi = F(".213"), F(".218")
    assert F(".2")+F(".09")*(exp_bounds(2*weight)[1]-1) < hi
    assert 2-F(4, 3)*hi**2 > F("1.93")
    assert F(".99")*(F(".2")+F("1.93")*F(".09")*weight) > lo
    rl = sin(left)[0]/ri1
    assert rl > F("1.029")
    assert rl*(sin(left)[0]/cos(lo)[1])**2 > F(".915")

    # m0 = 2m at y=1.01. The potential profile U is symmetric about .5
    # in the sense U(1-z)=1-U(z), so int U dz=1/2, even for a delayed crest.
    ml, mh = R0[0]*(1-P0[1]**2), R0[1]*(1-P0[0]**2)
    assert F(".975") < ml < mh
    e_rb2 = (sin(b)[1]/cos(hi)[0])**2
    assert e_rb2 < F(".912")
    edge = F("1.02")
    grad = edge**2 * F(".0001")**2 / F(".01")
    assert mh+rb1*(3*e_rb2*F(".005")*edge**2+grad) < F(".995")
    # Gamma^2 >= F > .048 all the way to R=1.08, including static vacuum.
    assert e_rb2*edge**2 + grad < F(".952")
    assert F(".219")**2 < F(".048")

    # B=-a_-/g on Sigma is Gamma-|Ht|R. Writing u=|Ht|R gives
    # B>.14 iff F>.14^2+2u*.14. The core obeys the first bound as well.
    for end, fraction in (("1.0045", "1"), ("1.009", ".5")):
        y = F(end)
        u = y*F(fraction)*sin(b)[1]*tan(hi)[1]
        assert 1-e_rb2*y*y > F(".14")**2+2*F(".14")*u
    assert F(".219") > F(".14")   # Ht=0 from y=1.009 outwards


def exterior():
    # The static vacuum starts at Re<1.061. Include both comparison rays.
    for r in map(F, ("1.062", "1.063", "1.065")):
        assert F(".106") < r/(10*F(".995")) < r/(10*F(".975")) < F(".110")
    # s(x) >= x+.1 log((x-.1)/.9) > -.41; s(x) <= x < .11.
    assert exp_bounds(F("5.16")/4)[0]**4 > F(".9")/F(".006")
    # Schwarzschild flight at X=1.8 takes < 5-.11 even from .106,
    # and at X=3 takes > 5+.41 even from .110. Log bound < 6.
    assert exp_bounds(F("1.5"))[0]**4 > F("1.7")/F(".006")
    assert 2*(F("1.8")-F(".106"))+F(".2")*6 < 5-F(".11")
    assert 2*(3-F(".110")) > 5+F(".41")
    assert F("1.8")**2-F(".5")*F("4.8") > 0
    assert 3+F(".5")/2 < F("4.8")


def diamond():
    low, high, mass = F("1.029"), F("1.08"), F(".995")
    dr, dm = high-low, mass-F(".915")
    assert dr == F(".051") and dm == F(".08")
    assert 1-mass/low > F(".033")
    # The integrand increases with mass. Exponentiate the exact primitive.
    ratio = (high-mass)*low / ((low-mass)*high)
    assert 1 < ratio < exp_bounds(mass*F(".873"))[0]
    # Both initial field values can equal Delta on smaller cones.
    # 4(max(Y-Delta,0))^2 <= 2 dm int dR/(R(R-M_e)).
    assert 2*dm*F(".873") < 4*(F(".1871")-F(".0001"))**2
    assert F(".1871") < F(".20")
    q = F(1, 2)*(dr/F(".219"))*(dr/F(".14"))*3
    assert q < F(".128") and 1-2*q/(1-q) > 0
    # Independent check of the future early kernel in parent-readout.
    assert tan(F("1.414"))[1]+F("3.5") < 10
    qf = (F(".76")*(2+2*10**2+F("3.5")**2+F(".01"))+F("9.2")) / 1024
    assert qf < F(".169")
    return q, qf


def central():
    # First drop: the continuation bound starts on s<=.004 before a
    # hypothetical stop, at theta in (.213,.218). Then -1<=z_s<=2.
    y0, onset, end = F(".000075"), F(".20"), F(".20005")
    assert end-onset == F(".00005")
    assert F(".218")+F(".004") < F(".225")
    assert F(".213")-2*F(".004") > 0
    assert sin(F(".225"))[1] < F(".25")
    # |H|<.25 and v<sqrt(6)<2.45 imply e-V/3> .00124 until Y=y0.
    assert F("2.45")**2 > 6
    assert F(".01")*F(".89")**6/3-F(".25")*F("2.45")*y0 > F(".00124")
    assert 6*F(".00124") > F(".086")**2
    assert y0/F(".086") < F(".0009") < F(".004")
    assert F(".218")+F(".0009") < F(".219")
    # z_Y<=2/sqrt(6), and z increases on the intermediate zero plateau.
    assert (2*end)**2 < 6*(F(".198")-F(".034"))**2
    beta, angle = F(".76"), F(".225")
    # Bootstrap |z|<.225. Since rho_Y/rho=sin(z)*sqrt(B/2), one has
    # e_i/e<=exp(2*.225*sqrt(3/2)*end), where B=3-V/e <= 3.
    assert F("1.225")**2 > F(3, 2)
    assert 2*angle*F("1.225")*end < F(".111")
    assert 3-3*beta*exp_bounds(F(".111"))[1] > F(".44")
    # B>.44 gives z_Y>=-.56/sqrt(.88)>-.60 through the second rise.
    assert F(".56")**2 < F(".60")**2*F(".88")
    assert F(".219")+F(".60")*(end-onset) < angle
    # lambda=beta E_i/r_c^2; e_c<=e_i and E_i/e_i>=1-c/3.
    assert beta*(1-F(".01")/3) > F(".757") > F(".75")
    assert 1+tan(angle)[1]**2-F(".75") < F(1, 3)
    assert halflo-angle > F("1.34")


if __name__ == "__main__":
    wall()
    exterior()
    qminus, qfuture = diamond()
    central()
    print("Writer strip OK. Exact q_past, q_future bounds:", qminus, qfuture)
