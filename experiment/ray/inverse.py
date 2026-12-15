"""Strict inverse R2 brackets at x=1/2, using only rational arithmetic."""
import argparse
import csv
from fractions import Fraction as Q
from functools import lru_cache
from io import StringIO
from math import isqrt
from pathlib import Path

from check import Interval, trig

UNIT = 10**12
GRID = 2**64
PATH = Path(__file__).with_suffix(".csv")


@lru_cache(maxsize=None)
def integral(ticks):
    u = Q(ticks, 2*UNIT)  # omega^2

    def values(k):
        z = Q(k, GRID)
        c, sinc = trig(Q(1), u*z*z)
        s = sinc*z
        return c, s, c*Q(1, 2) + s*(-u*(1-z/2))

    # Keep omega*z <= 1. For u > 1 we verify a negative sign at this cut.
    left = 0
    right = GRID if u <= 1 else isqrt(GRID**2*u.denominator // u.numerator)
    sign = values(right)[2]
    if sign.lo > 0 and right == GRID:
        left = right
    else:
        assert sign.hi < 0
        while right-left > 1:
            mid = (left+right)//2
            sign = values(mid)[2]
            if sign.lo > 0:
                left = mid
            else:
                assert sign.hi < 0
                right = mid

    # Monotonicities on [left,right]: C decreases, S and 1/(2-z) increase.
    cl, sl, _ = values(left)
    cr, sr, _ = values(right)
    c, s = Interval(cr.lo, cl.hi), Interval(sl.lo, sr.hi)
    l, r = Q(left, GRID), Q(right, GRID)
    ratio = Interval(1/(2-l), 1/(2-r))
    body = (Interval(l, r) + c*s)*Q(1, 2)
    tail = c*c*Interval(1-r, 1-l)*(ratio*ratio + ratio + 1)*Q(1, 3)
    return body + tail, "end" if left == GRID else "interior"


def threshold(b):
    left, right = 0, 64*UNIT
    while right-left > 1:
        mid = (left+right)//2
        value, _ = integral(mid)
        if value.lo*b*b > 1:
            left = mid
        else:
            assert value.hi*b*b < 1
            right = mid
    low, branch = integral(left)
    high, other = integral(right)
    assert low.lo*b*b > 1 > high.hi*b*b and branch == other
    return left, right, branch


def digits(ticks):
    return f"{ticks//UNIT}.{ticks%UNIT:012d}"


def make_table():
    output = StringIO()
    writer = csv.writer(output, lineterminator="\n")
    writer.writerow(["quantity", "b", "lower", "upper", "branch"])
    intervals = {}
    for i in (110, 115, 120, 125, 130):
        lo, hi, branch = threshold(Q(i, 100))
        intervals[i] = (lo, hi)
        writer.writerow(["Gcrit", f"1.{i-100}", digits(lo), digits(hi), branch])
    a, b = intervals[130]
    c, d = intervals[120]
    writer.writerow(["G130_over_G120", "", digits(a*UNIT//d), digits(-(-b*UNIT//c)), ""])
    return output.getvalue()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    table = make_table()
    if args.write:
        PATH.write_text(table, encoding="utf-8")
    elif PATH.read_text(encoding="utf-8") != table:
        raise AssertionError("Recalculated table differs from inverse.csv")
    print(table, end="")

