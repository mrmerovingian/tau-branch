"""Conformal profiles for the compact Euclidean wall. No spectral fitting."""
import csv
import math
from pathlib import Path


def profile(z):
    c = math.cosh(2*z)
    t = math.tanh(2*z)
    k = 1 + math.sqrt(2)
    f = math.sqrt(c) + k*math.cosh(z) - math.sinh(z)
    H = -(math.sqrt(c)*t + k*math.sinh(z) - math.cosh(z))/f
    p2 = 2/(f*c**1.5)
    Q = 1 - p2/6
    QL = H*H - p2/6
    # log derivative of |phi'|, then of |phi'|/sqrt(Q)
    lam = H/2 - 1.5*t
    dlam = (H*H - 1 - p2/2)/2 - 3/c**2
    w = lam/Q
    dw = dlam/Q + (p2/3)*w*w
    return 1/f, p2, Q, QL, w*w + dw - 3*Q, w*w - dw


def main():
    path = Path(__file__).resolve().parents[1]/"data"/"wall-modes.csv"
    with path.open("w", encoding="utf-8", newline="") as dst:
        out = csv.writer(dst, lineterminator="\n")
        out.writerow(("z", "a", "p2", "Q", "QL", "W", "partner"))
        for i in range(-400, 401):
            z = i/100
            out.writerow([f"{z:.2f}", *(f"{v:.14g}" for v in profile(z))])


if __name__ == "__main__":
    main()
