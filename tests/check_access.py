"""Check the causal wedge at the true vacuum edge, independent of the CSV generator."""
import csv
from fractions import Fraction as F
from math import exp, factorial, fsum, log, sqrt, tanh
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from analysis import access


def layer():
    # From the initial-angle proof of 0.32, theta<=.1615 on the first pulse.
    # sin(2 theta)>=sin(1.98*y)>=1.95*y. Integrate p(y)*y by symmetry.
    assert F("1.98")-F("1.98")**3*F(".14")**2/6 > F("1.95")
    assert F(".198")+F("1.95")*F(".09")*F(".088") > F(".2134")
    sin_lo = sum((-1)**k*F("1.2")**(2*k+1)/factorial(2*k+1) for k in range(6))
    cos_hi = 1-F(".2134")**2/2+F(".2134")**4/24
    q, Q = F(".909"), F(".914")
    assert (sin_lo/cos_hi)**2 > q
    s, e = F("1.01"), F("1.02")
    # On the original layer the integral of the potential fraction is .015.
    m_lo = q*(1+F("2.99")*F(".015"))
    m_hi = Q*(1+3*e**2*F(".015"))+e**2*F(".02")**2*F(".01")
    assert F(".1065") < F(".102")/m_hi < F(".102")/m_lo < F(".1075")
    # For the wider plateau displacement integrate the linear equation
    # for w=Gamma^2, not the pointwise density upper bound.
    assert 1-Q*s*s > F(".0675")
    assert 1/e-3*Q*e > F("-1.82")
    assert e*F(".0901")**2/F(".01")+F(".01") < F(".839")
    x = F(".839")
    assert sum(x**i/factorial(i) for i in range(10))+2*x**10/factorial(10) < F("2.32")
    assert F(".0675")/F("2.32")-F(".0182") > F(".0108")
    assert F(".1")/(1-F(".0108")) > F(".101")
    # Positive radius even for the largest pulse, by integrating (b^2)'.
    assert F("1.806")**2-(F(".1")+F("4.8"))/4 > F("1.4")**2
    assert F("2.229") + F(".25") < 3


def increasing(z):
    if z <= 0 or z >= 1:
        return float(z >= 1)
    return (1+tanh(.5/(1-z)-.5/z))/2


def graph(mode, xe):
    if mode == "anchor":
        return 1., 1.
    if mode == "early":
        return xe, xe+.1*log((xe-.1)/.9)
    if mode == "late":
        return xe, xe
    assert mode == "smooth"
    n = 8000
    # Remove the rapid variation near x=.1 with x=.1+.9 exp(-z).
    dz = log(.9/(xe-.1))/n
    def weight(z):
        return 1-increasing(1.8*exp(-z)-.3)
    val = fsum((1 if i in (0, n) else 4 if i % 2 else 2)*weight(i*dz)
               for i in range(n+1))
    return xe, xe-.1*dz*val/3


N = 256
PROFILE = [increasing(i/(2*N)) for i in range(2*N+1)]


def propagate(y5, b):
    # Integrate y=b(v)^2, y'=sqrt(y)-mu. No radius ODE from access.py.
    y = y5*y5
    h = .5/N
    for j in range(N):
        low, mid, high = PROFILE[2*j:2*j+3]
        k1 = sqrt(y)-.1-(b-.1)*low
        k2 = sqrt(y+.5*h*k1)-.1-(b-.1)*mid
        k3 = sqrt(y+.5*h*k2)-.1-(b-.1)*mid
        k4 = sqrt(y+h*k3)-.1-(b-.1)*high
        y += h*(k1+2*k2+2*k3+k4)/6
    return sqrt(y)


def main():
    layer()
    intervals = access.proof()
    assert intervals["shifted"].lo > 0 and intervals["original"].lo > 0
    assert intervals["upper"].hi < 0
    with (ROOT/'data/parent-ends.csv').open(newline='') as stream:
        row, = csv.DictReader(stream)
    xe = 1.02*float(row['Rb'])/(10*float(row["mass2"]))
    assert .1065 < xe < .1075
    refs = {k: graph(k, xe) for k in ("early", "late", "smooth", "anchor")}
    assert refs["early"][1] < refs["smooth"][1] < refs["late"][1]
    tables = {k: [] for k in refs}
    with (ROOT/'data/access.csv').open(newline='') as stream:
        reader = csv.DictReader(stream)
        assert reader.fieldnames == "B x0 nu0 y5 y55 gap cut mode".split()
        for row in reader:
            tables[row["mode"]].append(row)
    roots = {}
    for mode, rows in tables.items():
        x, nu = refs[mode]
        assert len(rows) == 189
        last = float("inf")
        for j, row in enumerate(rows, 4):
            b, y5, end, gap = map(float, (row["B"], row["y5"], row["y55"], row["gap"]))
            assert b == j/40 and abs(x-float(row["x0"])) < 1e-13
            assert abs(nu-float(row["nu0"])) < 5e-13
            assert abs(2*(y5-x)+.2*log((y5-.1)/(x-.1))+nu-5) < 2e-12
            assert abs(propagate(y5, b)-end) < 4e-11
            assert abs(end-b-gap) < 1e-14 and gap < last
            last = gap
            if gap > 0:
                assert abs(float(row['cut'])+2*end+2*b*log(end/b-1)-5.5) < 5e-11
            else:
                assert row["cut"] == ""
        lower, upper = .1, 4.8
        for _ in range(40):
            mid = (upper+lower)/2
            if propagate(y5, mid) > mid:
                lower = mid
            else:
                upper = mid
        roots[mode] = (lower+upper)/2
        print(mode, 'B*', f"{roots[mode]:.9f}")
    assert 2.10 < roots["late"] < roots["smooth"] < roots["early"] < 2.35
    assert 3.0074 < roots["anchor"] < 3.0075
    print("756 rows and outward bounds verified")


if __name__ == '__main__':
    main()
