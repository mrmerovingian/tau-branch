"""Independent one-ray optimisation, x=1/2, G=2. Python 3.10+, standard library.

Only the comparison samples use binary floats. The bounds are rational and
the optimiser never reads the analytic answer or the other experiments.
"""
from __future__ import annotations

import argparse
import csv
from dataclasses import dataclass
from fractions import Fraction as Q
from io import StringIO
from itertools import product
from math import cos, isqrt, sin, sqrt
from pathlib import Path
from random import Random

HERE = Path(__file__).resolve().parent
SEED = 7802
BITS = 32
DIGITS = 14
SCALE = 10**DIGITS


@dataclass(frozen=True)
class Interval:
    lo: Q
    hi: Q

    def __add__(self, other):
        if not isinstance(other, Interval):
            other = point(other)
        return Interval(self.lo + other.lo, self.hi + other.hi)

    def __mul__(self, other):
        if not isinstance(other, Interval):
            other = point(other)
        vals = [a * b for a in (self.lo, self.hi) for b in (other.lo, other.hi)]
        return Interval(min(vals), max(vals))


def point(value):
    v = Q(value)
    return Interval(v, v)


def trig(length, u):
    """Alternating Taylor sums through degrees 24/25 and 26/27."""
    assert 0 <= length <= 1 and 0 <= u <= 1
    c = term_c = Q(1)
    s = term_s = length
    arg = -u * length * length
    for i in range(1, 14):
        term_c *= arg / ((2*i-1) * 2*i)
        term_s *= arg / (2*i * (2*i+1))
        if i < 13:
            c += term_c
            s += term_s
    return Interval(c + term_c, c), Interval(s + term_s, s)


def step(f, p, length, u):
    """Exact evolution of f''=-u f and integral of f^2 over a constant cell."""
    c, s = trig(length, u)
    a = (c * s + length) * Q(1, 2)
    d = ((c * s * -1 + length) * (Q(1, 2) / u)
         if u else point(length**3 / 3))
    cost = f*f*a + f*p*s*s + p*p*d
    return f*c + p*s, p*c + f*s*(-u), cost


def margin(f, p, remaining, slack):
    """Test continuation by zero focusing, requiring f(1)+p(1) >= slack*f(1)."""
    end = f + p*remaining
    assert end.lo > 0
    test = end * (1 - slack) + p
    if test.lo > 0:
        return True
    if test.hi < 0:
        return False
    raise ArithmeticError("Taylor enclosure failed to separate zero")


def optimise(n, slope):
    """Greedy nodal optimum via viability, with the middle cell bracketed.

    The last viable all-full prefix is found by monotone binary search.
    Once the constraint binds, all subsequent controls must be zero.
    """
    h = Q(1, n)
    initial = (point(1), point(slope))
    def full_ok(k):
        f, p, _ = step(*initial, k*h, Q(1))
        return margin(f, p, 1-k*h, slope)
    left, right = 0, n
    assert full_ok(left) and not full_ok(right)
    while right-left > 1:
        mid = (left + right)//2
        if full_ok(mid):
            left = mid
        else:
            right = mid
    f, p, first = step(*initial, left*h, Q(1))
    tail = 1 - right*h

    def shoot(u):
        g, q, middle = step(f, p, h, u)
        feasible = margin(g, q, tail, slope)
        return feasible, g, q, middle

    low, high = Q(0), Q(1)
    for _ in range(BITS):
        mid = (low+high)/2
        if shoot(mid)[0]:
            low = mid
        else:
            high = mid

    def verify(u, expected):
        ok, g, q, part = shoot(u)
        assert ok == expected
        last, derivative, final = step(g, q, tail, Q(0))
        assert min(f.lo, g.lo, last.lo) > 0
        return first + part + final, last + derivative
    below, d_low = verify(low, True)
    above, d_high = verify(high, False)
    assert 0 < above.lo <= below.hi and d_low.lo > 0
    if slope == 0:
        assert d_high.hi < 0
    return left, low, high, below.hi, above.lo, d_low.lo


def inverse_sqrt_floor(x):
    return isqrt(SCALE**2 * x.denominator // x.numerator)


def decimal(ticks):
    if ticks < 0:
        return "-" + decimal(-ticks)
    return f"{ticks // SCALE}.{ticks % SCALE:0{DIGITS}d}"


def down(q):
    return decimal(q*SCALE//1)


def up(q):
    return decimal(-((-q*SCALE)//1))


def bound_row(n):
    slack = Q(1, n*n)
    k, u, _, cost_hi, _, past = optimise(n, slack)
    j, _, v, _, cost_lo, _ = optimise(n, Q(0))
    # Strict feasibility on the lower side. The upper side includes the
    # possible intra-cell advantage of every continuous control.
    lower = inverse_sqrt_floor(cost_hi / (1-slack)**2)
    upper = inverse_sqrt_floor(cost_lo * (1-slack)**2) + 1
    assert Q(lower, SCALE)**2 * cost_hi < 1
    assert Q(upper, SCALE)**2 * cost_lo * (1-slack)**2 > 1
    assert 0 < lower < upper
    return [n, str(slack), k, str(u), down(past), up(cost_hi), decimal(lower),
            j, str(v), down(cost_lo), decimal(upper), decimal(upper-lower)]


def reference_checks(small):
    """Independent check by direct enumeration and random, nonmonotone controls."""
    rng = Random(SEED)
    lines = []
    for n in ([8] if small else [8, 16]):
        slope = Q(1, n*n)
        _, _, _, high, low, _ = optimise(n, slope)
        h = 1.0/n
        levels = [0., .5, 1.] if n == 8 else [j/64 for j in range(65)]
        tables = []
        for u in levels:
            w = sqrt(u)
            c = cos(w*h)
            s = sin(w*h)/w if w else h
            integral_s2 = (h-c*s)/(2*u) if u else h**3/3
            tables.append((c, s, -u*s, (h+c*s)/2, s*s, integral_s2))
        profiles = (product(tables, repeat=n) if n == 8 else
                    (rng.choices(tables, k=n) for _ in range(4096)))
        count = passed = 0
        best = float("inf")
        for profile in profiles:
            count += 1
            f, p, cost = 1., float(slope), 0.
            for c, s, m, a, cross, d in profile:
                cost += f*f*a + f*p*cross + p*p*d
                f, p = f*c + p*s, p*c + f*m
            assert f > 0
            if (1-float(slope))*f+p >= 0:
                passed += 1
                best = min(best, cost)
        assert 0 < passed < count and best >= float(low) - 1e-12
        lines.append(f"sample N={n} feasible={passed}/{count} "
                     f"best_I={best:.10f} greedy_I<={up(high)}")
    return lines


def run(small):
    buffer = StringIO()
    writer = csv.writer(buffer, lineterminator="\n")
    writer.writerow(["N", "slope", "full", "u_lower", "past_lower",
                     "I_upper", "b_lower", "relaxed_full", "u_upper",
                     "relaxed_I_lower", "b_upper", "gap_upper"])
    for power in range(3, 7 if small else 17):
        row = bound_row(2**power)
        writer.writerow(row)

    lines = [f"x=1/2 G=2 H=2 seed={SEED} bisection_bits={BITS}"]
    lines.extend(reference_checks(small))
    lines.append(f"N={row[0]} b_lower={row[6]} b_upper={row[10]} gap={row[11]}")

    # Remove only the past condition. Full focusing on every cell is optimal.
    slope = Q(1, row[0]**2)
    f, p, cost = step(point(1), point(slope), Q(1), Q(1))
    bad = inverse_sqrt_floor(cost.hi / (1-slope)**2)
    assert f.lo > 0 and (f+p).hi < 0 and Q(bad, SCALE)**2*cost.hi < 1
    assert (f+p).hi <= Q(up((f+p).hi)) < 0
    assert Q(bad, SCALE) > Q(row[10])
    lines.append(f"without_past b={decimal(bad)} D<={up((f+p).hi)}")
    return buffer.getvalue(), "\n".join(lines) + "\n"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--small", action="store_true", help="quick check, no files")
    group.add_argument("--write", action="store_true", help="write local results")
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("Run without -O so the verification assertions remain active")
    table, result = run(args.small)
    if args.small:
        print(table, end="")
    else:
        for name, content in (("bounds.csv", table), ("result.txt", result)):
            if args.write:
                (HERE/name).write_text(content, encoding="utf-8")
            elif (HERE/name).read_text(encoding="utf-8") != content:
                raise AssertionError("Unexpected result in " + name)
    print(result, end="")


if __name__ == "__main__":
    main()

