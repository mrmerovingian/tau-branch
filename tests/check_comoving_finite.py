"""Rational checks for the conditional finite-amplitude bounds. --write makes the CSV."""
import csv
from fractions import Fraction as F
from pathlib import Path
import sys

from check_comoving_bound import geometry, incoming
from check_focusing import arm


H = F(1, 512)
MU_LO, MU_HI = F("1.014"), F("1.015")
RMIN, RMAX = F(90), F(140)
W = F(43, 32)
TOL = F(".003")
SLO, SHI = F(".795"), F("1.035")
DX = F(1, 32)+TOL
START, END = F(23, 16)+TOL, F(20, 16)-TOL
GAMMA = 1+F("1e-16")
Q = F(".34")
BMIN = F("2.72")
DMAX = F("1.8e-6")
UP = F("1.324e-6")
PATH = Path(__file__).resolve().parents[1] / "data" / "comoving-finite.csv"


def exp_upper(x, step=1, n=16):
    # step=1 gives exp(x), step=2 gives cosh(sqrt(x)).
    y = term = F(1)
    for k in range(1, n+1):
        term *= x
        for i in range((k-1)*step+1, k*step+1):
            term /= i
        y += term
    ratio = x/(n*step+1)**step
    assert 0 < ratio < 1
    return y+term*ratio/(1-ratio)


def constraints():
    # Bounds within the old canonical diamond, M=2*m_MS.
    left, right = F("1.029"), F("1.08")
    mlow, mhigh = F(".915"), F(".995")
    assert arm(True)[-200][3] < F(".2")
    assert 1-mhigh/left > F(".033")
    assert 1+(right/5)**2 < (F("1.25")-right/5)**2
    assert F("1.25")*exp_upper((mhigh-mlow)/(left-mhigh)) < 14
    # P+ decreases, P- can grow. g=F/(P+ P-).
    assert F(".033")/(F("1.25")*14) > F(".001")
    m = (right-left)*(F("280e-12")*F("1.05"))**2/(2*F(".001"))
    assert m < F("2.3e-18")
    assert GAMMA**2*(1-m/(left*F(".033"))) > 1
    assert m/(left*F(".033")) < 900*F("280e-12")**2 < F("1e-16")
    assert F(".95") < left/(right*GAMMA) < right*GAMMA/left < F("1.05")


def cones():
    geometry()
    incoming()
    assert F(".79999") > SLO and F(33, 32) < SHI
    assert SLO+F(1, 4)-DX > 1
    assert SLO-F(29, 32)-DX > F("-.15")
    assert F("1.18")+F(".15")*H+F(".002")*F(".976") < F("1.19")
    assert F(".128")+F("1.15")*F(".169")+F(".017") < Q
    assert F("1.8") < 2-F(".01")*H**2*F(".216")**2
    assert 2+2*F(".216")**2 < F("2.2")
    # After switching on the receiver, c(s0) and dZ/ds_hat give
    # |Z-s_hat| <= 10^-5 (s0-s_hat)+h² s0³/6 for s_hat<=s0.
    err = F("1e-5")*(F(9, 8)-SLO)+H**2*F(9, 8)**3/6
    assert err < SLO*F("1e-5")
    assert 2*F(".99999")**2/(1+F("1e-5"))**2-F("1e-14") > F("1.8")
    assert 2*F("1.00001")**2/(1-F("1e-5"))**2+2*H**2*START**2 < F("2.2")
    # Read radii on the zero-input solution.
    xi_min = F(".204")-H*F(9, 32)
    assert (xi_min-xi_min**3/6)/(MU_HI*H*F(33,32)) > RMIN
    assert F(".207")/(MU_LO*H*F(".8")) < RMAX
    # A sufficient clock tolerance near the first window and start of the second.
    assert F(".1414")**2 < F(".02")
    assert TOL*F(".1414")*H**3*(MU_LO*F(".99999")*F("1.12"))**2 > F("4e-12")
    assert F("1.128") == F(9, 8)+TOL < END
    assert F(".99")**2 > F(".96")
    assert F("1.01")**2/END**2 < F(".68")
    assert F("1.01")**2/SLO**2 < F("1.68")
    assert F("2.2")/SLO**2 < F("3.6")
    assert F("1.8") > F("1.5")*F("1.01")**2
    assert W == (START+END)/2
    assert START-END-F(1, 16) == F(".131")
    assert START-END-F(1, 16)-4*TOL == F(".119")


def amplitudes():
    assert (1-2*Q)/(2*F(".897")*(1-Q)) > F(".27")
    usup = GAMMA*F(".75")/(2*F(".896")*(1-Q))
    usup *= exp_upper(F("1.15")*F("2.2")/(2*END))
    assert usup < F("1.749")
    # Factor 1/4 = Duhamel coefficient times m²/mu².
    direct = H*F("1.749")*F(".68")*F("1.15")*F(".131")/4
    dsup = direct*exp_upper(F("3.6")*(START-SLO)**2, step=2)/RMIN
    assert dsup < DMAX
    assert 3-F("1.5")*F("1.68")*(F("1.128")-SLO)**2 > BMIN
    assert BMIN**2 == F("7.3984")
    assert DMAX**2 == F("3.24e-12")
    assert 2*DMAX/BMIN < UP


def remainder():
    # Bounds per unit perturbation, using only rational inequalities.
    t, u = F(".646"), F(".333")
    assert START-SLO < t and F("1.128")-SLO == u
    assert exp_upper(F("1.15")*F("2.2")/(2*END)) < F("2.76")
    assert exp_upper(F("3.6")*t**2, 2) < F("1.86")
    assert exp_upper(F("3.6")*u**2, 2) < F("1.21")
    assert F(".75")/(2*F(".896")) < F(".42")
    assert GAMMA*F(".75")/(2*F(".896")*(1-Q)) < F(".635")
    assert H*F("1.749")*F(".68")*F("1.15")*F(".131")/4 * exp_upper(
        F("3.6")*(START-SLO)**2, 2) < H*F(".083")
    dU = F("2.76")*((F(".42")+F(".635"))/(1-Q)+F("1.749"))
    dM = F("1.86")*(F(".083")*t*t/2 + F("1.15")/4*(F("1.749")+F(".68")*F(".131")*dU))
    dP = F("1.21")*(F(".28")*u*u/2 + 3*u)
    assert dU < F("9.24") and dM < F("1.408") and dP < F("1.228")
    assert t*F("3.6")*F(".083")+F(".68")*F(".131")*F("1.749")/2 < F(".272")
    assert u*(F("3.6")*F(".28")+3*F("1.68")) < F("2.02")
    dD = H/RMIN*(F("1.408")+F(".272")+F(".083"))
    dB = RMAX/RMIN*(F("1.228")+F("2.02")+F(".28"))
    assert dD < F("3.83e-5") and dB < F("5.49")
    assert 2/MU_LO*(3*F("3.83e-5")+DMAX*F("5.49")) < F(".00025")
    assert F(".00025")*F(".00001")*10**12 == 2500


def text(x, digits):
    den = 10**digits
    n = (x*den)//1
    return f"{n//den}.{n%den:0{digits}d}"


def bound(x):
    lo = SHI+DX-x
    hi = min(F(7, 8), 2*END-SHI-DX-x)
    assert 0 < lo < hi <= F(7, 8)
    area = F(".27")*(F(5, 8)*(hi-lo)
                     - (max(hi-F(1, 4), 0)**2-max(lo-F(1, 4), 0)**2)/2)
    d = area*H*F(".96")*F(".119")/(4*RMAX*MU_HI*W**2)
    base = int(2*BMIN*10**12*d)-1
    ratio = 6*MU_LO*d/(9+DMAX**2)
    assert 0 < base < 2*BMIN*10**12*d and F("6.48e-10") < ratio < UP
    assert F(text(area, 21)) == area
    return dict(x=text(x, 8), front_lo=text(lo, 8), front_hi=text(hi, 8),
                integral=text(area, 21), d=text(d, 21), base=str(base), contrast=text(ratio, 21))


def main():
    constraints()
    cones()
    amplitudes()
    remainder()
    rows = [bound(F(i, 256)) for i in range(96, 233)]
    assert len(rows) == 137 and rows[0]["base"] == "5215" and rows[-1]["base"] == "59436"
    assert all(int(x["base"]) < int(y["base"]) for x, y in zip(rows, rows[1:]))
    assert F(rows[-1]["contrast"]) > F("7.38e-9")
    if sys.argv[1:] == ["--write"]:
        with PATH.open("w", newline="", encoding="utf-8") as out:
            wr = csv.DictWriter(out, fieldnames=rows[0], lineterminator="\n")
            wr.writeheader()
            wr.writerows(rows)
    with PATH.open(encoding="utf-8", newline="") as inp:
        assert rows == list(csv.DictReader(inp))
    print("OK: initial constraints, normalized flux, finite-geometry bounds, "
          "137 conditional margins 5215–59436, contrast < 1.324e−6 A/b")


if __name__ == "__main__":
    main()
