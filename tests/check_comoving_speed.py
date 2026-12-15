"""Exact geometric margins for free probes. --write regenerates the CSV."""
import csv
from fractions import Fraction as F
from pathlib import Path
import sys
from math import ceil


H = F(1, 512)
Z_START = F(3, 2)
Z_END = F(4, 5)
L = F(".99999")
R_COEF = F("1.56")
PATH = Path(__file__).resolve().parents[1] / "data" / "comoving-speed.csv"


def check_geometry():
    # Inputs from check_comoving_bound: .7736<T<.776, mu<1.015, Z>.8.
    assert Z_START-H**2*Z_START**3/6 > F("1.49999")
    assert 1-H**2*Z_START**2 > L**2
    xi_max = F(".98")-F(".7736")+F(30, 32)*H
    assert xi_max < F(".209")
    assert F("1.015")*Z_START/(1-F(".209")**2/2) < R_COEF
    assert Z_START-Z_END < F(".70001")*L
    xi_min = F(".98")-F(".776")-H*(F(9, 32)+F(".70001"))
    assert xi_min-xi_min**3/6 > F(".2")
    assert xi_max+F(".70001")*H < 1
    assert F(5, 2)*H*F(".70001")**2 < F(".0024")
    # An outward radial speed .08 need not stay in a half-width 1/32.
    assert F(".08")*(F("1.49999")**2-F(33, 32)**2)/(3*F("1.00001")) > F(1, 32)


def limit(d):
    # D(v) < d iff v < limit(d) for 0<d<(Z_START-Z_END)/L.
    assert 0 < d*L < Z_START-Z_END
    return 2*Z_START*L*d/(Z_START**2-Z_END**2+(L*d)**2)


def below(v, d):
    # Direct check before division by v and inversion of the square root.
    if v == 0:
        return d > 0
    rhs = 1-v*L*d/Z_START
    return rhs > 0 and 1-v*v*(1-(Z_END/Z_START)**2) > rhs*rhs


def fixed(n):
    assert 0 <= n < 100000
    return f"0.{n:05d}"


def allowance(i):
    dr = F(i, 10**5)
    d = F(1, 32)-R_COEF*dr
    top = ceil(limit(d)*10**5)-1
    assert below(F(top, 10**5), d) and not below(F(top+1, 10**5), d)
    radial = ""
    if d > F(".0024"):
        ceiling = (d-F(".0024"))/F(".70001")
        k = ceil(ceiling*10**5)-1
        assert F(k, 10**5) < ceiling <= F(k+1, 10**5)
        radial = fixed(k)
    return dict(dr=fixed(i), speed=fixed(top), radial=radial)


def main():
    check_geometry()
    d = F(".03119950")
    assert below(F(".0581"), d)
    assert d+R_COEF*F(".00003") < F(1, 32)
    assert d/F(".20") < F(".156") < F(".157") < F(1, 6)
    assert F(".157")+F(1, 3) < F(1, 2)
    assert F(".041")*F(".70001")+F(".0024") < F(1, 32)
    rows = [allowance(i) for i in sorted([*range(0, 2001, 10), 3])]
    assert len(rows) == 202
    assert rows[0]["speed"] == "0.05819" and rows[0]["radial"] == "0.04121"
    assert rows[1]["speed"] == "0.05810"
    assert allowance(500)["speed"] == "0.04368"
    assert all(a["speed"] > b["speed"] for a, b in zip(rows, rows[1:]))
    if sys.argv[1:] == ["--write"]:
        with PATH.open("w", newline="", encoding="utf-8") as out:
            writer = csv.DictWriter(out, fieldnames=rows[0], lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)
    with PATH.open(encoding="utf-8", newline="") as inp:
        assert rows == list(csv.DictReader(inp))
    print("OK: 202 radius tolerances, speed .0581, deflection < .157h, radial bound .041")


if __name__ == "__main__":
    main()
