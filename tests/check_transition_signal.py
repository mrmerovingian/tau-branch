"""Rational margins for the linear wave in the closed FLRW model.

The ODE bracket 1.25<T<1.46 is certified in check_transition.py.
This file checks inequalities, not nonlinear evolution or a threshold
for the amplitude. Units of the signal estimates are A*ell and A*ell**2.
"""
from fractions import Fraction as F

ELL = F(1, 512)
T_MIN, T_MAX = F("1.25"), F("1.46")
HALF_PI_LO = F("1.57")
ETA_I, ETA_D, CANONICAL = F("-.7"), F(".85"), F("1.10")
P_MAX = F(".65")
C = F(".01")


def upper_p_integral(u):
    return min(F(".6"), u)**2/4 + P_MAX*max(F(0), u-F(".75"))


def cos_upper(z):
    return 1-z*z/2+z**4/24


def cos_lower(z):
    return 1-z*z/2


def polar_bounds():
    # eta>=0. Write r=exp(lg)*cos(theta), B=exp(lg)*sin(theta).
    # Then lg'>=-p-.01, .99<=theta'<=1+p. Reflection gives |h|
    # for negative eta. tan(z)>=z+z^3/3 follows by differentiation.
    for u, h_max in ((ETA_D, F("2.4")), (CANONICAL, F("7.3"))):
        z = HALF_PI_LO-u-upper_p_integral(u)
        assert z > 0 and 1/(z+z**3/3)+P_MAX < h_max
    r_d = ((1-upper_p_integral(ETA_D)-C*ETA_D)
           * cos_lower(ETA_D+upper_p_integral(ETA_D)))
    assert r_d > F(".41")
    t = (1-C)*CANONICAL
    h_l = ((1-upper_p_integral(CANONICAL)-C*CANONICAL)*(t-t**3/6))
    assert h_l > F(".58") > F(".55")
    # H'=B'=(1-c*r^4)r>0 for eta>=1.10. Integrate down from r(T)=0.
    assert T_MIN-ELL/16 > CANONICAL
    return r_d, F(".55")


def wave_bound():
    # Extend Psi oddly through the pole. No opposite pulse or reflected
    # copy reaches the strip. The negative compensating lobe has v>xi_i.
    xi_i_floor = HALF_PI_LO + F(".8")
    assert xi_i_floor-ELL > T_MAX-ETA_I
    assert F(".8")+2*ELL < HALF_PI_LO
    assert 2*(ETA_D-ETA_I) > ELL
    # sin(xi_i)=cos(.8); the integrand sin(xi_i)^2/sin(xi) over
    # the positive lobe lies between sin_i^2/(sin_i+ell) and sin_i.
    lo, hi = cos_lower(F(".8")), cos_upper(F(".8"))
    free_min = lo**2/(4*(hi+ELL))  # plateau length ell/2
    free_max = hi/2
    assert free_min > F(".16") and free_max < F(".35")
    # Two truncated ramps have total variation <=2*(.3+.3).
    # Only the positive half includes the second pulse of mixing.
    variation = 2*(F(".3")+F(".3"))+2*P_MAX
    assert variation <= 3
    base = 2+P_MAX**2+C
    integral = ((ETA_D-ETA_I)*(base+2*F("2.4")**2)
                +(CANONICAL-ETA_D)*(base+2*F("7.3")**2)+3)
    q = ELL*integral/2
    assert q < F(".06")
    # The free upper bound U(v) is monotone in v and is attained for
    # eta>=.85. Thus the relative error also controls small U near the
    # front. This is needed for positivity of the later Volterra source.
    relative = q/(1-q)
    assert relative < 1 and relative*free_max < F(".04")
    assert free_min-relative*free_max > F(".12")
    assert 2-C > 0  # V=2+2*h^2-c*r^4 on the canonical end
    print(f"Duhamel norm upper bound {float(q):.14f}, "
          f"free lower bound {float(free_min):.8f}")
    return F(".12")


def receiver(r_d, h_l, amplitude):
    # Both v=xi_i and v=xi_i-7ell/32 meet the first-reading bound.
    sin_d_upper = cos_upper(F(".75"))
    assert sin_d_upper < F(".74")
    first = amplitude*r_d/sin_d_upper
    assert first > F(".06")
    # In the backwards triangle of (T,xi_inf) at eta>=T-ell/16,
    # xi_i-v is between ell/8 and ell/8+2*(T-eta).
    endpoint_shift = ELL/8
    assert endpoint_shift+2*(ELL/16) == ELL/4
    # For W=(a/a_L)*(1-H_L*a_L^3*integral r^2) solving W''=(V-1)W,
    # dr/deta=-H<=-H_L gives integral r^2<=r_L^3/(3 H_L).
    # Y>=W. Since r_L >= H_L*ell/16 and a_i>=1, sin(xi)<=1:
    future = amplitude*(1-F(1, 3))*h_l/16
    assert future == F(".00275") > F(".002")
    print(f"Early value > {float(first):.8f} A ell, "
          f"late value > {float(future):.8f} A ell^2")

    # The original v=xi_i event cannot reach the smaller endpoint v.
    # The slightly earlier phase within the same plateau can. For a
    # radial geodesic after launch, v'=1-p*r/sqrt(1+(p*r)^2).
    shift = 7*ELL/32
    assert 0 < endpoint_shift < shift < ELL/4
    assert ETA_D-F(".84") > ELL  # at rest before launch
    target = shift-endpoint_shift
    assert target == 3*ELL/32 < T_MIN-ETA_D  # slip at zero momentum
    p = 12000
    # Upper bound at p: r>=.55*(T_min-1.10) until 1.10, and
    # r>=.55*(T-eta) thereafter, using the same uniform floor .55.
    r_floor = h_l*(T_MIN-CANONICAL)
    slip = (CANONICAL-ETA_D)/(2*(p*r_floor)**2)+1/(p*h_l)
    assert slip < target
    print(f"Target slip {float(target):.9f} reached at 0 < p < {p}")


if __name__ == "__main__":
    receiver(*polar_bounds(), wave_bound())
