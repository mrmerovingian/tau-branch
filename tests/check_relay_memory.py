"""Exact rational bounds for the reference memory estimate in relay-signal.md.

The PDE sign argument and nonlinear continuation are analytic. This test
checks the numerical inequalities, including the detector's entire late cone.
"""
from fractions import Fraction as F

H, P, L = 40, 1400, 4096
ETA = F(1, 4096)
DELTA, XD, T = F(1, 50), F(1, 50), F(6, 5)


def exponential(x):
    """Enclose exp(x) for 0 <= x < 1 by a Taylor sum and geometric tail."""
    assert 0 <= x < 1
    term = total = F(1)
    for j in range(1, 13):
        term *= x/j
        total += term
    return total, total+term*x/(13-x)


def incoming(a_lo, a_hi):
    # x_T <= (.02+.03+.02) exp(.01). For X=x-D the exact relation is
    # X-X_D = J_c (exp(v-v_c)-1), J_c=(1+x_T)exp(-.01).
    half = ETA/2
    _, e = exponential(half)
    _, ramp = exponential(DELTA/2)
    xt_max = (XD+F(3, 100)+DELTA)*ramp
    j_max = (1+xt_max)*e
    assert xt_max < F(71, 1000)
    assert (1+XD)*(1-DELTA/2)*(1-half) > 1
    assert j_max < F(1072, 1000)
    assert j_max-1 < F(1, 5)  # by T even the rear is where s(x)=2.5x
    # t06 > T-log(1.6) > T-.6. The travel time to x=.6 from
    # x=1.02 is below .42. Hence the exterior anchor is at t>0.
    assert T-F(3, 5)-(F(102, 100)-F(3, 5)) > DELTA
    d_lo, d_hi = 1/(H*a_hi), 1/(H*a_lo)
    assert XD-d_hi-j_max*half > F(8, 1000)  # the front avoids x=0
    # At t_D-.001 a comoving detector at x_D is still ahead of the front.
    assert d_lo*H/1000 > j_max*half
    return XD-d_hi, XD-d_lo


def early_norm(a_hi):
    # L=R sqrt(Z). For t<=T the integrand is zero above x=.6. On
    # [.2,.6], J dt=-dx, s>=.5, and -( (1-x^2) s' )' >=0.
    edge = F(1, 5)
    slope = F(5, 2)
    before = (1-edge**2)*slope/(slope*edge)+2*edge
    assert before == F(26, 5)
    # On [T,T+.02] integrate -l'+2l^2, 0<=l<=1. Afterwards use
    # integral a(h_dot+2h^2) dt = [ah] + integral a h^2 dt.
    norm = ETA/2*(before+F(1072, 1000)*(1+2*DELTA+H*(2*a_hi-1)))
    assert norm < F(19, 1000) < F(54, 1000)
    # Even a sign-blind estimate with operator norm .054 suffices.
    z = F(5, 8)
    lower = 1-(1/(4*z*(1-z))-1)  # exp(-u) >= 1-u
    error = F(54, 1000)/(1-F(54, 1000))
    assert error < F(58, 1000)
    assert lower-error > F(85, 100)
    return norm


def detector(a_hi, X_lo, X_hi):
    # slip = [1-a_D/(sqrt(a_D^2+p^2)+p)]/(Hp), avoiding cancellation.
    low = (1-a_hi/(2*P))/(H*P)
    high = F(1, H*P)
    assert ETA/16 < low < high < ETA/12
    # One enclosure for the full momentum interval in the interactive figure.
    band_lo=(1-a_hi/(2*1250))/(H*1600)
    band_hi=F(1,H*1250)
    assert ETA/16<band_lo<low<high<band_hi<ETA/12
    x_inf_lo, x_inf_hi = X_lo+band_lo, X_hi+band_hi
    assert F(878, 100000) < x_inf_lo < x_inf_hi < F(879, 100000)
    # x_det(a)=x_inf+(sqrt(1+(p/a)^2)-1)/(Hp) lies in [x_inf,x_inf+D].
    # Before L the scale-weighted coordinate a*x is bounded even though
    # the initial x_D is larger than .009. After L every backward triangle
    # cut off at L lies in [x_inf-D,x_inf+D] at its intermediate time.
    d_l = F(1, H*L)
    assert d_l == ETA/40
    assert band_lo-2*d_l > ETA/80 and band_hi < ETA/8
    r_max = F(9, 1000)
    assert x_inf_hi+d_l < r_max
    assert L*x_inf_hi+F(1, H) < L*r_max
    # In conformal time tau=-D, Y''=2Y/tau^2. The powers -1,2 with
    # these coefficients solve Y(tau_L)=1 and Y'(tau_L)=0 exactly.
    w1, w2 = F(2, 3), F(1, 3)
    assert all(j*(j-1) == 2 for j in (-1, 2))
    assert w1+w2 == 1 and -w1+2*w2 == 0
    earlier = F(85, 100)/(F(5, 2)*L*r_max)
    late = w1*earlier
    assert earlier > late > F(6, 1000) > F(5, 1000)
    return low, high, late


def main():
    a_lo, a_hi = exponential(F(4, 5))
    assert F(22255, 10000) < a_lo < a_hi < F(22256, 10000)
    assert H*a_lo*XD > F(178, 100)
    X_lo, X_hi = incoming(a_lo, a_hi)
    norm = early_norm(a_hi)
    low, high, late = detector(a_hi, X_lo, X_hi)
    assert low > F(1784, 10**8) and high < F(1786, 10**8)
    assert norm < F(1884, 10**5) and late > F(6148, 10**6)
    print('Exact checks passed. Early norm < 0.01884, '
          'slip in (1.784e-5, 1.786e-5), late reference field > 0.006148')


if __name__ == '__main__':
    main()
