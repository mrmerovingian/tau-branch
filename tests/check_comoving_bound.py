"""Exact margins for a comoving readout around p0=1, d0=0. Use --write for CSV."""
import csv
from fractions import Fraction as F
from pathlib import Path
import sys

from check_focusing import arm
from check_readout_front import S, enclose


PATH = Path(__file__).resolve().parents[1] / "data" / "comoving-bound.csv"
H = F(1, 512)
S0 = F(9, 8)
W = F(43, 32)
SIN_UP = F(".207")
Z_MIN = F(4, 5)


def geometry():
    # Interval box with a single b range. enclose verifies V_end > (4/5)^3.
    # We do not use its estimate of the gap at fixed areal radius.
    _, e_lo = enclose(162, 280, 400)
    assert 100*e_lo > 27*S
    bar = F(".99999")
    assert 1 - S0**2*H**2 > bar**2
    # exp(bar theta) <= c0/Z < 45/32.
    theta = F(".343")
    v = bar*theta
    assert 1+v+v**2/2+v**3/6 > S0/Z_MIN
    assert 3*(1-theta**2/2) > F("2.82")
    sh = F(".79999")
    assert S0-(S0-Z_MIN)/bar > sh
    assert sh+F(7, 32) > 1 and sh-F(30, 32) > F("-.14")
    assert F(33, 32)-F(11, 32) == F(11, 16)
    assert F(15, 16) < F(31, 32) <= F(33, 32) < F(17, 16)
    # Check the wave kernel after W2 begins. In units of mu²,
    # (y²/2+dot q_phys²) <= rho <= rho0 = .01 (mu h S0)^6.
    mu_lo, mu_hi = F("1.014"), F("1.015")
    rho0 = F(".01") * (mu_hi*H*S0)**6
    assert rho0/mu_lo**2 < F("1e-17")
    assert 2*bar**2-1 > rho0/mu_lo**2
    assert 2*bar**2 > F(3, 2) + rho0/mu_lo**2
    # Use the certified r(.60) interval to bracket T and bound sin(xi).
    r, R, h, hmax = arm(False)[600][:4]
    assert h*h+r*r-R**6/300 > mu_lo**2 and hmax*hmax+R*R < mu_hi**2
    tmin, tmax = F(".7736"), F(".776")
    assert r > mu_hi*(tmin-F(".60"))
    s = tmax-F(".60")
    assert R < mu_lo*(s-s**3/6)
    xi = F(".98")-tmin+F(30, 32)*H
    assert 0 < xi < 1 and xi-xi**3/6+xi**5/120 < SIN_UP
    assert F(".98")-tmax-2*H > F(".199")
    assert F(30, 32)+F(3, 2)-sh < 2
    assert F("1.18")+F(".14")*H+F(".002")*(tmax+F(".20")) < F("1.19")
    assert tmax+F(".20") < F("1.18")-H


def incoming():
    r, R = arm(True)[-200][:2]
    assert F(".896") < r < R < F(".897")
    early = F(".128")
    assert F(3, 2)*F(".051")**2/(F(".219")*F(".14")) < early
    middle = H/2*(F(".76")*(2+200+F("3.5")**2+F(".01"))+F("9.2"))
    assert middle < F(".169")
    assert early+F("1.14")*middle < F(".321") < F(1, 2)
    q = F(".297")
    assert early+middle < q
    assert (1-2*q)/(2*F(".897")*(1-q)) > F(".32")
    # The unit plateau and the taper of F, then the width and centroid of W1.
    assert F(3, 4)+(1-F(3, 4))/2 == F(7, 8)
    assert (F(23, 16)-F(20, 16))-F(1, 16) == F(1, 8)
    assert (F(23, 16)+F(20, 16))/2 == W


def decimal(x, k):
    scale = 10**k
    n = x*scale//1
    return f"{n//scale}.{n%scale:0{k}d}"


def band(x):
    # Common part of [s_hat-x',2s'-s_hat-x'] for every |x'-x| <= 1/32.
    lo = F(33, 32)-x+F(1, 32)
    hi = min(F(7, 8), 2*F(20, 16)-F(33, 32)-x-F(1, 32))
    assert 0 < lo < hi <= F(7, 8)
    z = max(lo, F(1, 4))
    area = F(".32")*((z-lo)*F(5, 8)+(hi-z)*(F(7, 8)-(hi+z)/2))
    d = H**2 * Z_MIN * area / (32*W*W*SIN_UP)
    base = int(F("5.64")*10**12*d)-1
    assert 0 < F(base, 10**12) < F("5.64")*d
    assert d*F("5.64")-F(base, 10**12) >= F(1, 10**12)
    assert F(decimal(area, 16)) == area and F(decimal(d, 21)) <= d
    return dict(x=decimal(x, 8), front_lo=decimal(lo, 8), front_hi=decimal(hi, 8),
                integral=decimal(area, 16), d=decimal(d, 21), base=str(base))


def main():
    geometry()
    incoming()
    rows = [band(F(i, 256)) for i in range(96, 233)]
    assert [int(rows[i-96]["base"]) for i in (96, 128, 160, 192, 224, 232)] == [
        8093, 22483, 43170, 64755, 85441, 89713]
    assert all(int(b["base"]) > int(a["base"]) for a, b in zip(rows, rows[1:]))
    if sys.argv[1:] == ["--write"]:
        with PATH.open("w", newline="", encoding="utf-8") as out:
            wr = csv.DictWriter(out, fieldnames=rows[0], lineterminator="\n")
            wr.writeheader()
            wr.writerows(rows)
    with PATH.open(encoding="utf-8", newline="") as inp:
        assert rows == list(csv.DictReader(inp))
    print("OK: 162–280, E > .27, Z > .80, B > 2.82, 137 rows, base 8093…89713")


if __name__ == "__main__":
    main()
