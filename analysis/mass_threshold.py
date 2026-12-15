"""Rational enclosures for the last pulse in (M6), in units Lambda = 1."""
from fractions import Fraction as Q
from pathlib import Path
import csv

OUT = Path(__file__).resolve().parents[1] / "data" / "mass-threshold.csv"
FIELDS = "x A B eps delta M mu m_gap S_lo S_hi ru_lo ru_hi rv_lo rv_hi mS_lo mS_hi seam".split()


def star(r):
    return r * (1 - r*r/3) / 2


def scenario(slope, eps):
    # Intersect A^2 + A B + B^2 = 3 with A = 1 - slope*(B-1).
    t = 3*(slope-1)/(slope*slope-slope+1)
    A, B = 1-slope*t, 1+t
    x, delta = A/B, eps/64
    b, J = B-eps, 1+eps
    a = x*(b+delta)
    M = Q(1, 3) + Q(1, 10000)
    mu = (star(x*b) + star(b))/2
    assert 0 < a < 1 < b-delta and star(a) < mu < star(b) < Q(1, 3)
    # For any nonnegative, unit-integral profile of h'^2, concavity
    # gives r <= b+delta while r>0. Integrate the lower derivative
    # bound back to rule out a first crossing of b-delta.
    lo, hi = b-delta, b+delta
    u_lo, u_hi = 1-J*hi/b, 1-J*lo/b
    assert -1 < u_lo <= u_hi < 0
    # n = r*r_v. Its derivative along v=0 is (r^2-1)/2.
    n_lo = mu-star(b)+delta*(lo*lo-1)/2
    n_hi = mu-star(b)+delta*(hi*hi-1)/2
    assert n_lo <= n_hi < 0
    v_lo, v_hi = n_lo/lo, n_hi/hi
    m_lo, m_hi = star(hi)+u_hi*n_hi, star(lo)+u_lo*n_lo
    assert 0 < m_lo <= m_hi < Q(1, 3) < M
    seam = 2*B*(star(A)-star(A/2))/(M-star(B))
    assert seam > 0
    return (x, A, B, eps, delta, M, mu, M-mu, lo, hi,
            u_lo, u_hi, v_lo, v_hi, m_lo, m_hi, seam)


def rows():
    for s in (Q(8, 7), Q(6, 5), Q(5, 4)):
        for j in range(2, 7):
            yield scenario(s, Q(1, 10**j))


if __name__ == "__main__":
    with OUT.open("w", encoding="ascii", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(FIELDS)
        writer.writerows(rows())

