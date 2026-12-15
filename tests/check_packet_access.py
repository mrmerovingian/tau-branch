"""Check the 137 packet and readout bounds without importing the generator."""

import csv
from fractions import Fraction as Q
from math import factorial
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
H = Q(1, 512)
R = H / 160
DURATION = H / 128
C = Q("1.0001")
MU = Q("1.014")
PI_L, PI_H = Q("3.14"), Q(22, 7)
Z = Q("1.65")


def packet():
    l = Q(".9999") * Q(".99") / (Q("1.015")*H*Q("1.035"))
    u = C * Q("1.01") / (MU*H*Q(".795"))
    assert (1-R**2/6)**2 > Q(".9999")
    inside = 4*PI_L/3 * (l*R*7/8)**3 * Q(".9999")
    outside = 4*PI_H/3 * (u*R)**3
    assert Q("5.72e-7") < inside < outside < Q("2.02e-6")
    assert 2/(R/8) == 16/R
    grad = 4*PI_H*u*C*R*16
    assert Q("1.015")**2 + grad/inside < 1660**2
    assert 2*outside*Q("6e-7")**2 < Q("1.21e-9")**2
    assert Q("1.21e-9")**2*1660 < Q("2.45e-15")
    assert Q("1.56e-11")**2*MU > Q("2.46e-22")
    return inside


def probability():
    # Integrate the degree-11 Taylor lower polynomial in x²/2 for exp(-x²/2).
    integral = sum((-1)**j * Z**(2*j+1)/(2**j*factorial(j)*(2*j+1))
                   for j in range(12))
    assert integral > 0 and integral**2 > Q(".45")**2*2*PI_H
    m = Q("1.56e-11")
    assert 4*PI_H*Z**2 < Q("3.8e11")**2*MU*m**2
    assert 8*PI_H*Z**2 < Q("5.3e11")**2*MU*m**2
    assert 32*PI_H**2*Z**2 < Q("1.38e6")**4*m**2
    assert 8*PI_H**2*Z**2 < Q("9.8e5")**4*m**2


def support_and_rotation():
    # Future shadow of the compact interaction, and of the earlier source.
    assert C < Q("1.01")
    outer = Q("1.1")*(R+DURATION)
    assert outer + C*DURATION < H/40
    assert R + 2*C*DURATION < H/40
    assert DURATION < H/64 and Q(".79999") > Q(".795")
    assert 1 + DURATION/H + Q("1e-5") < Q(33, 32)
    # On the flat part of the time cutoff, the angle integral is logarithmic.
    ratio = (R + 39*DURATION/40)/(R+DURATION/40)
    assert ratio == Q(71, 33)
    z = (ratio-1)/(ratio+1)
    log_lower = 2*(z + z**3/3 + z**5/5)
    assert PI_H / (2*log_lower) < Q("2.1")
    # Instantaneous Hamiltonian, including a positive edge potential.
    metric_factor = (C/Q(".9999"))**5
    bound = metric_factor*(Q("2.1")*Q("1.1"))**2 / (PI_L**2-outer**2)
    assert bound < Q(".55")
    assert Q("1.5")*bound < Q(".83") and 3*bound < 2*Q(".83")
    assert Q(".83") < Q(".92")**2


def early_leak():
    """Exterior estimates on the leading compensating shell, § 6."""
    edge, outer, horizon = Q("1.073"), Q("1.078"), Q("1.065")
    m_lo, m_hi = Q(".915"), Q(".995")
    assert 1 - m_lo/outer < Q(".4")**2
    width = Q(".4")*H/Q(".896")
    assert width < Q(".000872")
    assert edge + 2*H/Q(".896") < outer
    assert outer/(10*m_lo) < Q(".118") < Q(".25")
    assert Q(".118") + (Q("5.5")+Q(".41"))/2 < Q("3.25")
    assert Q("3.25") * 10*m_hi < 34
    dust_exponent = Q(".5")*Q("4.8")/(2*Q("1.8")**2)
    assert dust_exponent < Q(".4")  # log(1.5) > 2*(1.5-1)/(1.5+1)
    jacobian = Q("1.5")/(2*(1-m_hi/edge))
    assert jacobian < 11
    assert width*11/edge < Q(".01") < Q(".02")
    assert width/(edge-horizon) < Q(".11") < Q(".12")
    assert Q("1.5")*(Q(".051")/Q(".219"))*(Q(".051")/Q(".14")) < Q(".128")
    q = Q(".22")
    assert Q(".129") + Q(".02") + Q(".12")/2 < q
    lower = (1-q/(1-q))*Q(".95")*Q(".75")*H/(2*Q(".897"))
    assert lower > Q(".0005")
    duration = 2*34*Q(".12")
    assert duration == Q("8.16") and Q(".0005")**2/duration > Q("3e-8")
    print("early radiation and flux bounds OK")


def packet_purity():
    """A local test of the one-mode covariance determinant, § 7."""
    l, u = Q(482), Q(642)
    assert Q(".9999")*Q(".99")/(Q("1.015")*H*Q("1.035")) > l
    assert C*Q("1.01")/(MU*H*Q(".795")) < u
    radius = Q("2.01")*R
    assert 2*(radius**2/2-radius**4/24) > 4*R**2
    assert radius < H/40
    assert 2*Q(".011")/H + 1 + 2/Q(".2") < 30
    assert 6*(1-radius**2/2) - 120*R*(u/l)**2 > 5
    assert 6+120*R < 7
    vol = 4*PI_H*(u*radius)**3/3
    assert vol*16 < Q(".017")**2
    assert vol*(16*Q("1.015")**2 + 144/(l*R)**2) < 9**2
    assert vol*(4*Q("1.015")**2 + 85/(l*R)**2)**2 < 11000**2
    den = 1660*9*(11000+2*1660*9+1660**2*Q(".017"))
    gap = Q("2.8e-6")
    assert (5/(u*R)**2)**2*Q("5.72e-7") > gap*den
    assert 1+gap > (1+2*Q("6.9e-7"))**2
    print("vacuum covariance gap OK")


def check_csv(inside):
    path = ROOT / "data" / "packet-access.csv"
    with path.open(encoding="utf-8", newline="") as stream:
        rows = list(csv.DictReader(stream))
    assert len(rows) == 137
    previous = Q(0)
    for i, fields in enumerate(rows):
        x, d, m, coeff = [Q(fields[key]) for key in ("x", "dmin", "mmin", "imin")]
        assert x == Q(3, 8) + Q(i, 256)
        lower = 1 + R/H - x
        upper = min(Q(7, 8), 2*Q("1.247") - 1 - R/H - x)
        assert 0 < lower < upper and upper > Q(1, 4)
        # Integrate the flat part plus the linear correction independently.
        corr = (upper-Q(1, 4))**2 - max(0, lower-Q(1, 4))**2
        area = Q(".27")*(Q(5, 8)*(upper-lower)-corr/2)
        numerator = H*Q(".119")*Q(".96")*area
        denominator = 560*Q(43, 32)**2
        assert d*denominator <= numerator < (d+Q("1e-22"))*denominator
        assert m**2 <= 2*inside*d*d < (m+Q("1e-24"))**2
        assert coeff <= MU*m*m < coeff + Q("1e-36")
        assert m > previous
        previous = m
        for key, power, lower_factor, target in (
            ("vacuum", 2, MU*m*m, 4*PI_H*Z*Z),
            ("linear", 2, MU*m*m, 8*PI_H*Z*Z),
            ("squeezed", 4, m*m, 32*PI_H**2*Z*Z),
        ):
            n = int(fields[key])
            assert (n-1)**power*lower_factor < target <= n**power*lower_factor
        assert m > Q("1.89e-12")
    assert x == Q(29, 32) and m > Q("1.56e-11")
    print("packet access OK: 137 rational certificates")
    print("X=29/32:", rows[-1])


def main():
    inside = packet()
    probability()
    support_and_rotation()
    early_leak()
    packet_purity()
    check_csv(inside)


if __name__ == "__main__":
    main()
