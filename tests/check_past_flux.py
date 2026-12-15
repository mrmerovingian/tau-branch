"""Rational margins for the original wall, plus a separate CSV comparison.

All inequalities proving the flux barrier use exact arithmetic, including
Taylor bounds. The sampled quadrature at the end is for scale only.
"""
import csv
from fractions import Fraction as Q
from math import factorial
from pathlib import Path

from check_parent_bounds import sin, cos


def exp_bounds(x):
    assert 0 <= x < 2
    lo = sum(x**n / factorial(n) for n in range(18))
    return lo, lo + 2*x**18/factorial(18)


def bounds():
    b, alpha, beta = Q("1.20"), Q("1.0137"), Q("1.0163")
    r0, re, delta = Q("1.01"), Q("1.02"), Q(".0001")
    # C(-u) supported on [.04,.14], symmetric around .09.
    weight = Q("1.1")*(Q(".06")+Q(".02"))
    assert weight == Q(".088")
    angle = Q(".218")
    assert Q(".2")+Q(".09")*(exp_bounds(2*weight)[1]-1) < angle
    assert weight+Q(".2")*Q(".01")*angle < Q(".0885")
    inv_rho = exp_bounds(Q(".0885"))[1]
    lo_s, hi_s = sin(b)
    lo_c = cos(angle)[0]
    assert lo_c/inv_rho > Q(".89")
    assert lo_s > Q(".93") and hi_s*inv_rho/lo_c < Q("1.044")
    assert (hi_s/lo_c)**2 < Q(".912")
    assert Q("2.99")*lo_s**2 > Q("2.58")
    # The potential rolls on a proper subset of .37 < z < .63.
    z = Q(".37")
    assert exp_bounds(1/z-1/(1-z))[0] > 3
    assert alpha == r0 + z/100 and beta == re - z/100
    grad = re**2 * delta**2 / Q(".01")
    assert grad < Q("1.041e-6")
    coeff = r0**3+Q(".015")*beta**2
    mass = Q(".912")*coeff+grad
    assert mass < Q(".954")
    assert (hi_s/lo_c)**3*inv_rho*coeff + Q("1.044")*grad < Q(".9941")
    available = Q(".003684")
    assert 3*Q(".912")*(Q(".5")-z)*Q(".01")*beta**2+grad < available
    # Lower bound for both gradients of the mass and for the paired flux.
    f = Q(".057")
    assert 1-Q(".954")/alpha > f and 1-Q(".954") == Q(".046")
    assert available/(alpha*f) < Q(".064")
    assert f > (Q(".223")*exp_bounds(Q(".064"))[1])**2
    d = Q(".00333")
    assert (2*alpha**2*d)**2 * 2*Q("2.58")*f > Q(".00371")**2
    assert available < Q(".00371")
    assert Q(".1414")**2 < Q(".02")
    assert Q(".1414")*Q(".89")**2*Q(".03") > Q(".00336") > d
    # Time in the initial arclength gauge, not local proper time off the slice.
    assert 1-Q(".93")**2/re < Q(".4")**2
    assert (beta-alpha)*Q(".93")/Q(".8") > Q(".003")
    assert ((beta-alpha)*Q("1.044"))**2 < 4*f*Q(".0057")**2
    assert (re-alpha)*Q(".93")/Q(".8") > Q(".0073")
    assert ((re-alpha)*Q("1.044"))**2 < 4*f*Q(".0139")**2


def samples():
    path = Path(__file__).resolve().parents[1]/"data"/"parent-layer.csv"
    with path.open() as f:
        raw = {Q(row["ratio"]): row for row in csv.DictReader(f)}
    rows = [raw[Q(j, 10000)] for j in range(10137, 10201)]
    me = float(rows[-1]["mass2"])
    ma = float(rows[0]["mass2"])
    rb = float(raw[1]["R"])
    assert me < .9941 and (me-ma)/rb < .003684
    assert min(1-float(v["compact"]) for v in rows) > .057
    t, estimates = 0., []
    for a, b in zip(rows, rows[1:]):
        t += (float(b["R"])-float(a["R"]))*(1/float(a["Gamma"])+1/float(b["Gamma"]))/4
        if Q(b["ratio"]) in (Q("1.0163"), Q("1.02")):
            estimates.append(t)
    assert .003 < estimates[0] < .0057 and .0073 < estimates[1] < .0139
    print("Past flux OK. Sample M_e, M_e-M_a, conformal half-lengths:", me, me-ma, *estimates)


if __name__ == "__main__":
    bounds()
    samples()
