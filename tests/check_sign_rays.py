"""Check A=0 null-ray endpoints independently of the evolution code.

Run with --reference to compute the two reference coordinates without the CSV.
The default mode also checks the finest vacuum grid in each direction.
"""

import argparse
import csv
import math
from pathlib import Path


TABLE = Path(__file__).resolve().parents[1] / "data" / "sign-flow.csv"


def tortoise(q):
    # q=1/r. Integrate dx0/dr = 7r/[(r-1)(2-r)(r+3)] with x0(3/2)=0.
    # The log(q) terms cancel. Real log|.| across each simple horizon
    # is the continuation of the logarithm of the absolute Kruskal product.
    # The finite value at q=0 is thus the actual endpoint, not a cutoff.
    return (7 / 4 * math.log(abs(1 - q))
            - 14 / 5 * math.log(abs(2 * q - 1))
            + 21 / 20 * math.log((1 + 3 * q) / 9))


def radius_offset(x):
    # Both initial feet lie in copies of the static interval 1<r<2.
    # Keep d=r-1 directly to reduce cancellation near the inner turning point.
    low, high = 0.0, 1.0
    for _ in range(66):
        d = (low + high) / 2
        static_x = (7 / 4 * math.log(2 * d) - 14 / 5 * math.log(2 * (1 - d))
                    + 21 / 20 * math.log(2 * (4 + d) / 9))
        if static_x < x:
            low = d
        else:
            high = d
    d = (low + high) / 2
    assert abs(tortoise(1 / (1 + d)) - x) < 1e-10
    return d


def distance(d, direction, n):
    # On the initial slice |dX|=|dr|/(r sqrt(f0)).
    # Measure theta from the common extremum (r=2 out, r=1 in).
    # r=2-sin²(theta) or 1+sin²(theta) removes the square-root singularity.
    assert n % 2 == 0 and direction in (-1, 1)
    turn = 2 if direction == 1 else 1
    angle = math.asin(math.sqrt(1 - d if direction == 1 else d))
    step = angle / n

    def value(i):
        a = turn - direction * math.sin(i * step)**2
        return 2 * math.sqrt(7 / (a * (a + 3)))

    # For G(r)=2 sqrt(7)/sqrt(r(r+3)), Leibniz gives |G^(k)|<=sqrt(7) k!
    # on [1,2]. Since |r^(j)(theta)|<=2^(j-1) for j>=1, the fourth
    # theta derivative is bounded by 160 sqrt(7). Simpson truncation on
    # both legs is <=2*(pi/2)^5*160*sqrt(7)/(180*n^4), apart from rounding.
    total = math.fsum((1 if i in (0, n) else 4 if i % 2 else 2) * value(i)
                      for i in range(n + 1))
    return step * total / 3


def reference(direction, q_end):
    # The ray labels are t-dir*x = -dir*x_start and t+dir*x = dir*x_other.
    # Both feet have t=0 on the unwrapped bifurcation slice. Continuing the
    # two labels via absolute Kruskal factors gives x_start+x_other=2*x_end.
    # The second foot is in the reflected block, so the distances ADD.
    # At T=0, V=T+X equals X of that foot. No factor of two is needed.
    x_start = -direction * 3 / 16
    x_other = 2 * tortoise(q_end) - x_start
    feet = radius_offset(x_start), radius_offset(x_other)
    coarse, fine = (sum(distance(d, direction, n) for d in feet)
                    for n in (1024, 4096))
    assert abs(fine - coarse) < 5e-11
    return fine


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--reference", action="store_true")
    args = parser.parse_args()
    expected = {"out": reference(1, 0.0), "in": reference(-1, 51 / 50)}
    for label, exact in expected.items():
        print(f"{label} V = {exact:.14f}")
    if args.reference:
        return
    with TABLE.open(encoding="utf-8", newline="") as stream:
        rows = [row for row in csv.DictReader(stream) if float(row["A"]) == 0]
    for label, exact in expected.items():
        candidates = [row for row in rows if row["direction"] == label]
        assert candidates, f"no vacuum solution for {label}"
        n = max(int(row["N"]) for row in candidates)
        for row in candidates:
            if int(row["N"]) == n:
                error = abs(float(row["V"]) - exact)
                assert error < 1e-7, (label, n, row["V"], exact, error)
                print(f"{label} N={n}, |V-Vref| = {error:.3g}")


if __name__ == "__main__":
    main()
