"""Rational certificates for the finite odd signal in notes/signal-energy.md."""

from fractions import Fraction as Q
from math import factorial


def hyperbolic_upper(x, odd):
    """Bound cosh(k x) or sinh(k x)/k with k²=3.6."""
    assert x >= 0 and odd in (0, 1)
    t = Q("3.6") * x**2
    n = 12
    total = sum(t**j / factorial(2*j + odd) for j in range(n))
    first_omitted = t**n / factorial(2*n + odd)
    ratio = t / ((2*n + odd + 1) * (2*n + odd + 2))
    assert 0 <= ratio < 1
    return x**odd * (total + first_omitted / (1 - ratio))


def bessel_upper(t, extra=0):
    """Sum t^j / (j! (j+extra)!) from j=0 to infinity, with remainder."""
    assert t >= 0 and extra in (0, 1)
    n = 12
    total = sum(t**j / (factorial(j)*factorial(j+extra)) for j in range(n))
    first_omitted = t**n / (factorial(n)*factorial(n+extra))
    ratio = t / ((n+1)*(n+1+extra))
    assert 0 <= ratio < 1
    return total + first_omitted / (1 - ratio)


def main():
    h = Q(1, 512)
    d = Q(".003")
    dx = Q(1, 32) + d
    s_lo, s_hi = Q(".795"), Q("1.035")
    a, c = Q(20, 16)-d, Q(23, 16)+d
    w_area = c - a - Q(1, 16)
    assert (a, c, w_area) == (Q("1.247"), Q("1.4405"), Q(".131"))
    assert a > Q("1.128") and Q("1.8") > Q(3, 2)*Q("1.01")**2
    assert Q("2.2") / s_lo**2 < Q("3.6")
    x_hi = Q(29, 32) + dx
    assert s_lo - x_hi > -Q(".15") and s_lo + Q(1, 4) - dx > 1
    far = 2*a - s_hi - x_hi
    assert far == Q(".5185")

    weight = (1 + Q(1, 10**16)) / (2 * Q(".896") * Q(".66"))
    time_norm = Q("1.1") / a
    width = Q("1.15")
    moment = Q("0.65") / width
    peak = weight * Q(3, 4) * (1 + moment*(bessel_upper(width*time_norm)-1))
    edge = weight * (1-far) * bessel_upper((1-far)*time_norm, 1)
    assert edge < Q(".5") and peak < Q("1.102")
    half_int = w_area * Q("1.01")**2 * (1/a**2 + 1/c**2) / 4
    cosh, sinh = [
        sum(hyperbolic_upper(x-s_lo, odd) for x in (a, c)) / 2
        for odd in (0, 1)
    ]
    m = half_int * peak * sinh
    jp = half_int * peak * cosh
    jm = half_int * (peak*(cosh-1) + edge)
    assert m < Q(".02750") and jm < Q(".04444") and jp < Q(".06703")

    mu_min, mu_max = Q("1.014"), Q("1.015")
    omega_l = Q(".99") / (mu_max*h*s_hi)
    omega_u = Q("1.01") / (mu_min*h*s_lo)
    l, u = Q(".9999") * omega_l, Q("1.0001") * omega_u
    xi_min = Q(".98") - Q(".776") - h*(Q(1, 4)+dx)
    xi_max = Q(".98") - Q(".7736") + h*x_hi
    sin_min = xi_min - xi_min**3/6
    assert 0 < xi_min < xi_max < 1
    assert 90 < l*sin_min and u*xi_max < 140
    assert h/sin_min < Q(".010") and Q("1.00001") * Q("1.01") / s_lo < Q("1.28")
    assert omega_l > 482 and Q(".02")*Q(".27")/omega_u**4 > Q("1e-7")**2

    amp, speed, slope = Q("6e-7"), Q("1.29e-6"), Q(".78e-6")
    assert h*m/90 < amp
    assert max((jp+jm)/2, Q("1.28")*m)/(90*omega_l) < speed
    assert (max(jp, jm)/2+Q(".011")*m)/(90*omega_l) < slope
    density = speed**2 + slope**2 + (mu_max*amp)**2
    tilt = Q("1e-5")
    assert density*(1+tilt)/(1-tilt) < Q("2.7e-12")

    radius = h/40
    pi_hi, pi_lo = Q(22, 7), Q("3.14")
    assert Q(5, 16) + Q("1.0001")*Q(5, 8) < 1
    assert Q(".79999") > s_lo and 1 + Q(1, 64) + Q("1e-5") < Q(33, 32) < s_hi
    vol = 4*pi_hi*(u*radius)**3/3
    assert vol < Q("1.30e-4")
    assert vol*Q("2.7e-12") < Q("3.51e-16")
    eigenvalue = (l/u)**3 * ((pi_lo/radius)**2-1)/u**2
    assert eigenvalue > 4200
    cost = 1 / (16*(amp**2 + speed**2/(mu_min**2+4200)))
    assert cost > Q("1.73e11") and Q("1.73e11") / Q("1.30e-4") > Q("1.33e15")

    outer_radius = h/32
    vol_out = 4*pi_hi*(u*outer_radius)**3/3
    assert vol_out < Q("2.52e-4")
    assert 2/(outer_radius-radius) == 320/h and 320/(h*l) < 340
    coarse = Q("2.6e-4")*(speed**2 + (slope+350*amp)**2 + (mu_max*amp)**2)
    assert coarse < Q("1.16e-11")
    gradient_sq = 4*pi_hi*omega_u*Q("1.0001")**2*outer_radius**2*320/h
    assert gradient_sq < Q("4.93") < Q("2.221")**2
    assert vol_out < Q("2.52e-4") < Q(".01588")**2
    local = (amp*Q("2.221")+slope*Q(".01588"))**2
    local += Q("2.52e-4")*(speed**2+(mu_max*amp)**2)
    assert local < Q("1.82e-12")
    room = Q("2.66e-14") - 2*Q("2.52e-4")*speed**2/mu_min
    assert room > 0 and 4*amp**2*Q("2.52e-4")*Q("1.82e-12") < room**2
    td = 2*Q("2.52e-4")*(amp**2+(speed/mu_min)**2)
    assert td < Q("1e-15")
    print("signal energy OK (exact rational bounds)")
    print("P, P_edge, M, J+, J- upper bounds:", *(float(x) for x in (peak, edge, m, jp, jm)))
    print("density, volume, local cutoff:", *(float(x) for x in (density, vol, local)))
    print("displacement S and T_d bounds:", 2.66e-14, float(td))
    print("Dirichlet and meter lower bounds:", float(eigenvalue), float(cost))


if __name__ == "__main__":
    main()
