"""Independent rational grid identities and all interval endpoints. Standard Python 3."""
from csv import DictReader
from fractions import Fraction as Q
from itertools import product
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def algebra():
    # X=r_u, Y=r_v, h=c_u/c, k=c_v/c, p=phi_u.
    # For (M4) after multiplication by c the residual has separate
    # degrees <= (2,2,1,1,1,2) in (r,X,Y,c,h,p). Test a tensor grid
    # with one more distinct abscissa than each degree. The second
    # derivative identity follows from u <-> v.
    for r, X, Y, c, h, p in product((Q(1,2), Q(1), Q(2)), (-2, 0, 1),
                                    (-1, 2), (1, 3), (0, -2), (-1, 0, 2)):
        xx = h*X-r*p*p/2
        xy = (c*(r*r-1)-2*X*Y)/(2*r)
        dm = (1-r*r)*X/2 + (X*X*Y+r*xx*Y+r*X*xy-r*X*Y*h)/c
        assert 2*c*dm + r*r*Y*p*p == 0
        # Equation used for propagation of both signs below r=1.
        Ru = 2*r*X
        assert 2*(X*X+r*xx) == (h+X/r)*Ru-r*r*p*p
        assert 2*(X*Y+r*xy) == c*(r*r-1)

    # (M3) at r=1. Parameter v along r=1, du/dv=-Y/X.
    # l=c^-1 partial_u, k_vector=partial_v. Multiply by X^2.
    # Separate degrees <= (2,1,1,1,2) in (X,Y,h,k,p).
    for X, Y, h, k, p in product((Q(1), Q(2), Q(3)), (-1, 1), (1, -1),
                                 (0, 2), (-2, 0, 1)):
        xx, xy = h*X-Q(p*p, 2), -X*Y
        derivative = (xy-Y*xx/X)/X-k+Y*h/X
        assert derivative == -k-Y+Y*p*p/(2*X*X)


def table():
    seen = set()
    with (ROOT / "data" / "mass-threshold.csv").open(encoding="ascii") as f:
        for row in DictReader(f):
            d = {key: Q(value) for key, value in row.items()}
            x, A, B, eps, delta = (d[k] for k in ("x", "A", "B", "eps", "delta"))
            assert (x, eps) not in seen
            seen.add((x, eps))
            assert 0 < A < 1 < B and x*B == A and A*A+A*B+B*B == 3
            assert delta*64 == eps
            b, J = B-eps, 1+eps
            a = x*(b+delta)
            M, mu = d["M"], d["mu"]
            assert M == Q(10003, 30000) and M-mu == d["m_gap"]
            assert 12*mu == 3*(1+x)*b-(1+x**3)*b**3
            assert 3*a-a**3 < 6*mu < 3*b-b**3
            assert d["seam"] * (6*M-3*B+B**3) == 2*B*(3*A/2-7*A**3/8)
            assert d["seam"] > 0
            lo, hi = d["S_lo"], d["S_hi"]
            assert 1 < lo == b-delta < b+delta == hi < B
            # Optimize over independent endpoints for final r, average
            # r weighted by h'^2, and the unweighted average of r^2.
            points = []
            for r, mean, square in product((lo, hi), (lo, hi), (lo*lo, hi*hi)):
                u = 1-J*mean/b
                v = (6*mu-3*b+b**3+3*delta*(square-1))/(6*r)
                mass = r*(1-r*r/3+2*u*v)/2
                assert -1 < u < 0 and v < 0 and 0 < mass < Q(1, 3)
                points.append((u, v, mass))
            for name, entries in zip(("ru", "rv", "mS"), zip(*points)):
                assert min(entries) == d[name+"_lo"] and max(entries) == d[name+"_hi"]
    assert seen == {(x, Q(1, 10**i)) for x in (Q(11,26), Q(13,46), Q(2,11))
                    for i in range(2, 7)}


if __name__ == "__main__":
    algebra()
    table()
    print("OK: mass derivatives, level and trapping identities, 15 exact rows")

