"""Directed rational bounds for the local packet in notes/packet-access.md."""

import csv
from fractions import Fraction as Q
from math import isqrt
from pathlib import Path

OUT = Path(__file__).resolve().parents[1] / "data" / "packet-access.csv"
H = Q(1, 512)
RADIUS = H / 160
Z = Q("1.65")
MU = Q("1.014")
PI_UP = Q(22, 7)
LENGTH_LO = Q(".9999") * Q(".99") / (Q("1.015") * H * Q("1.035"))
VOL_LO = 4*Q("3.14")/3 * (LENGTH_LO*7*RADIUS/8)**3 * Q(".9999")


def decimal(q, places):
    """Exact decimal with truncation toward zero for nonnegative numbers."""
    assert q >= 0
    digits = 10**places
    integer = int(q * digits)
    return f"{integer // digits}.{integer % digits:0{places}d}"


def ceil_sqrt(q):
    root = isqrt(int(q))
    return root + (root*root < q)


def response(x):
    lo = 1 - x + Q(1, 160)
    hi = min(Q(7, 8), 2*Q("1.247") - 1 - x - Q(1, 160))
    assert 0 <= lo < hi <= Q(7, 8)
    pivot = max(lo, Q(1, 4))
    integral = Q(".27") * (
        (pivot-lo)*Q(5, 8) + ((Q(7, 8)-pivot)**2 - (Q(7, 8)-hi)**2)/2
    )
    return H * Q(".96") * Q(".119") * integral / (4*140*Q(43, 32)**2)


def row(x):
    dmin = decimal(response(x), 22)
    mmin = isqrt(int(2 * VOL_LO * Q(dmin)**2 * 10**48)) * Q(1, 10**24)
    imin = decimal(MU*mmin**2, 36)
    vacuum = ceil_sqrt(4*PI_UP*Z**2 / (MU*mmin**2))
    linear = ceil_sqrt(8*PI_UP*Z**2 / (MU*mmin**2))
    squeezed = ceil_sqrt(ceil_sqrt(32*PI_UP**2*Z**2 / mmin**2))
    return decimal(x, 8), dmin, decimal(mmin, 24), imin, vacuum, linear, squeezed


def main():
    with OUT.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(("x", "dmin", "mmin", "imin", "vacuum", "linear", "squeezed"))
        for k in range(96, 233):
            writer.writerow(row(Q(k, 256)))
    print(f"{OUT.name}: 137 certified packet positions")


if __name__ == "__main__":
    main()
