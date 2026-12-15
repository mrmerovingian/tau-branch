"""Rational and logarithmic checks for the explicit sufficient amplitude.

This is a check on constants and algebra. It does not integrate the field equations.
Astronomical powers are never materialised.
"""
from fractions import Fraction as F
from math import factorial
from check_focusing import arm
from check_comoving_finite import exp_upper


def early():
    f0 = F(".033")
    assert 1-F(".995")/F("1.029") > f0
    assert 1-F(".915")/F("1.08") < F(".16")
    ampl = exp_upper(F(".08")/F(".034"))
    assert F(".219")/ampl > F(".019")
    assert F("1.25")*ampl < 14
    assert f0/(F("1.25")*14) > F(".001")
    assert F(".16")/(F(".019")*F(".14")) < 100
    assert F(".16")/F(".019") < 10
    assert F(".001")*f0 > F(".005")**2
    assert F(".051")/F(".219") < 2*F(".12")
    assert (1+F(".12")*10**8)*exp_upper(F("2.4")) < 10**9
    assert 10**4+F(".12")*(101+10**18) < 10**20
    assert F(".051")*F("1.05")**2/F(".002") < 29
    assert 3*2*2*10**4 < 10**6
    assert F(".03")*F(".1414")*F(".896")**2 > F(".001")
    print("Early strip: t_p < .12, g > .001, g < 100, M-M0 < 29 A²")


def symbol():
    # In an orthonormal frame with q=(v,0,0,0), S=(a,-v H,-v H,-v H).
    # Evaluate the debraided equation independently, incl. nonzero g_phi.
    for j in range(-7, 8):
        g, dg, h = F(j, 2), F(j+11, 7), F(j+3, 8)
        N = F(1, 50)*F(7, 8)**6
        D = F(101, 100)*N
        k1 = N-dg-4*h*g+g*g/2
        k2 = D-k1+dg-6*h*g-3*g*g/2
        X, v = F(1, 2), F(1)
        def equation(a, s1):
            s = [a, s1, -h, -h]
            tr = -a+sum(s[1:])
            yq = -a*v*v
            # K and U terms independent of S_ab may be dropped here.
            ric00 = (k1-g*tr)*(v*v-X)-2*g*v*(a*v)
            return (k1+dg)*tr + (k2-2*dg)*yq + g*(sum(t*t for t in s)-tr*tr+ric00*v*v)
        assert equation(1, -h)-equation(0, -h) == -D
        assert equation(3, -h)-equation(2, -h) == -D
        assert equation(0, 1-h)-equation(0, -h) == N
    assert F(".994")**2 < F(100, 101) < F(".996")**2
    assert F(".02")*F(".17")**8 > F("1e-9")
    assert F(".02")*F(".17")**6 > F("1e-7")
    assert all(F(".17") < d[0] <= d[1] <= 1 for d in (arm(True)[-200], arm(False)[600]))
    print("Scalar symbol: 15 exact D,N checks, strict gap > .004 on w=1")


def scales():
    # S derivatives up to order 12. Each monomial contains S(1-S).
    assert 144**12 * 9 * factorial(24) < 10**60
    assert 10**60 * 20000**12 < 10**150
    # Layer exponents J_j = 10^(1000^(j+1)).
    assert 1000**41 < 10**150
    # B = 10^(10^200), C=10^(10^150). Compare log_10 values:
    assert 10**6 * 10**150 + 10 < 10**200
    # Therefore any 10 C^p for p<=10^6 is <B and exp(10 C^p)<E.
    # E=exp(B). Integers below are upper bounds on log_E of products.
    # One spare unit absorbs finite sums and algebraic factors <=C^10000.
    j1 = 2
    j2 = max(0, j1+j1)+2
    j3 = max(j1+j2, 3*j1)+2
    assert j2 <= 7 and j3 <= 14 and 3*j3+1 <= 35
    assert 3*50+1 < 160
    assert 160+2 < 170
    assert 170+2*35+2 < 250 and 250+2*35+2 < 330
    assert 330+2*35+2 < 420
    assert 420+5+1+12 < 450
    assert 450+20 < 500 and 1000-500 > 1
    print("Log scales: wall 420, interior 450, observables 500, amplitude -1000")


def markers():
    h = F(1, 512)
    assert F("1.18")+h/2 < F("1.19")
    assert F("1.18")-h-F(".976") > F(".20")
    assert F("1.18")+h/2-F(".80") > F(".38")
    assert F("1.18")-2*h-F(".976") > F(".199")
    assert F(".795")-F(9, 8)*F("1e-5") > F(".79")
    assert F(".1414")*F("1.014")**2*h**2*F(".79")**2*F(".51") > F("1e-7")
    assert F(".51")**2 < F(".27")
    assert F(".1414")**2 < F(".02")
    assert 1-F(".21")**2/2 > F(".97")
    assert F(".97")/(F("1.015")*h*F("1.51")) > 100
    assert F(".79999")-F(".795") > F(".004")
    assert F(".0311995")+F("1.56")*F(".00003") < F(1, 32)
    assert F(".90625")+F(1, 32)+F(".003")-F(".795") < F(".15") < F(1, 2)
    assert 8093-F(".00025")*F("1e-5")*10**12 == 5593
    print("Readout: clock derivative > 1e-7, incoming phase < .15 h, margin >= 5593")


if __name__ == "__main__":
    early()
    symbol()
    scales()
    markers()
