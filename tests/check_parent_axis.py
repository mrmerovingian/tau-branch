"""Independent analytic margins, phase windows and data checks for parent-axis.

No imports from analysis/. The tables describe a background ray and bounds
on u_0/epsilon; their comparison is not a nonlinear field evolution.
"""
import csv
from fractions import Fraction as F
from math import cos, exp, fsum, sin, sqrt, tan, tanh
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]/"data"
B, X, EPS = F("1.30"), F(".82"), F(1, 16384)
BETA = float(B)
SITE = float(X)
E = float(EPS)
C = cos(BETA)/cos(BETA+3*E)


def trig(x, sine=False):
    # For 0<=x<1.31 both power series have decreasing terms.
    assert 0 <= x < F("1.31")
    n = int(sine)
    term = val = x if sine else F(1)
    for j in range(1, 11):
        term *= -x*x/((2*j+n)*(2*j+n-1))
        val += term
    return val-term, val


def certificate():
    lo, hi = F("1.57079"), F("1.57080")
    cap = F("2.121")
    assert B+X+F("4.5")*EPS < cap
    assert X+cap < F("2.942") and X+F("1.01")*cap < 3
    assert B+4*EPS < lo and B-EPS > 0
    assert trig(B)[0] > trig(B+3*EPS)[1] > 0
    c_upper = trig(B)[1]/trig(B+3*EPS)[0]
    assert 1 < c_upper < F("1.01")
    # S'<=2 from cosh^2(z)>=1+z^2, hence |D'|<=4.
    assert 4*c_upper/trig(B-EPS, True)[0] < 5
    assert 6-F(".1")**2*25 > 0
    assert 4*(1+c_upper) < F("8.1")  # L1(G)/epsilon^2

    # Envelope for all phases, including the transition. For .35..36
    # use |Z|<=.72 and a decreasing, then the closed formula for a.
    z_max = F(".881")
    assert F(".72") < z_max and F(".9")*cap-F("1.0295") < z_max
    assert F("1.9") < 5*trig(z_max)[0]**2
    # Raise to 18 to clear the powers 1/2 and 10/9.
    assert (trig(F(".7"))[1]**9 * trig(F(".7055"))[1]**20
            < F("1.12")**18 * trig(z_max)[0]**20)
    assert trig(X, True)[1] < F(".74")
    # sqrt(5)*sinh(sqrt(5)*cap), positive series and geometric remainder.
    term = total = 5*cap
    for j in range(1, 16):
        term *= 5*cap**2/((2*j)*(2*j+1))
        total += term
    ratio = 5*cap**2/(32*33)
    assert ratio < 1
    bound = F("4.05")*(total+term*ratio/(1-ratio))
    assert bound < F("519.524") < 550

    # On both readout windows the contributing profile has z in [.45,.55].
    # D(z) = exp(w)/(1+exp(w)), w=1/z^2-1/(1-z^2).
    x = F(".55")**2
    w = 1/x-1/(1-x)
    prod = exp_lo = F(1)
    for j in range(1, 7):
        prod *= w/j
        exp_lo += prod
    assert w > 0 and exp_lo/(1+exp_lo) > F(".85")
    lower = 2*(F(".85")/2-550*EPS)/(F("1.12")*F(".74"))
    assert lower > F(".94457") > F(".94") and lower-F(".09") > F(".85")
    for offset in (0, 3):
        # Whole bundles: f!=0 at their origins. Rays reach chi=0 before
        # readout, with the inward family changing to the outward family.
        y0 = B+(offset+F(".45"))*EPS
        y1 = B+(offset+F(".55"))*EPS
        assert B+offset*EPS < y0 < y1 < B+(offset+1)*EPS < lo
        assert y1 < y0+X and y1+X < cap
        # At eta=.35, Z=-.70, chi=y-.35: cos(chi+Z)>0, cos(chi-Z)<0.
        assert 0 < y0-F("1.05") <= y1-F("1.05") < lo
        assert hi < y0+F(".35") < y1+F(".35") < 3*lo
        # At eta=y+X, chi=X, both future null derivatives positive.
        z0 = F(".9")*(y0+X)-F("1.0295")
        z1 = F(".9")*(y1+X)-F("1.0295")
        assert hi < X+z0 < X+z1 < 3*lo
        assert -lo < X-z1 < X-z0 < lo
    print("Exact bounds: Duhamel coefficient < 519.524 < 550, "
          "difference/epsilon > .94457 > .94")


def switch(x):
    if 0 < x < 1:
        return (1+tanh(.5/(1-x)-.5/x))/2
    return float(x >= 1)


def derivative(x):
    """d/dx of D(x), avoiding the endpoints and its flat maximum."""
    if not 0 < abs(x) < 1:
        return 0.
    z = x*x
    p = switch(z)
    return -2*x*p*(1-p)*(z**-2+(1-z)**-2)


def quad(f, a, b, panels=1):
    """Composite four-point Gauss quadrature, allowing reversed limits."""
    x = (sqrt((15-2*sqrt(30))/35), sqrt((15+2*sqrt(30))/35))
    w = ((18+sqrt(30))/36, (18-sqrt(30))/36)
    h = (b-a)/(2*panels)
    return h*fsum(weight*f(a+(2*j+1+sign*z)*h) for j in range(panels)
                  for z, weight in zip(x, w) for sign in (-1, 1))


def charge():
    # Integral of f sin^2(chi) dchi for each positive-radius shell,
    # independently of the integration-by-parts identity in the proof.
    for n in (128, 256):
        parts = [E*factor*quad(lambda z: derivative(z)*sin(c+E*z), -1, 1, n)
                 for c, factor in ((BETA, 1.), (BETA+3*E, -C))]
        assert parts[0] < 0 < parts[1]
        assert abs(fsum(parts)) < 1e-19 and abs(fsum(parts)) < 1e-10*abs(parts[0])
        norm = 2*(1+C)*quad(lambda z: switch(1-z*z), -1, 1, n)
        assert 0 < norm < 8.1
    print(f"Charge cancellation, reduced integral {parts[0]:.10g} + {parts[1]:.10g}")


def move(t, end, z, log_a):
    # Independent quadrature of the angle *and* its integral for log a.
    def rate(u):
        return -2+2.9*switch(100*u-35)
    def angle(u):
        return z+quad(rate, t, u)
    return angle(end), log_a+quad(lambda u: tan(angle(u)), t, end)


def ray():
    rows = []
    z = log_a = 0.
    for j in range(1061):
        t = j/500
        if j:
            pieces = 32 if .35 < t <= .36 else 1
            for i in range(pieces):
                v = (j-1+i/pieces)/500
                z, log_a = move(v, v+1/(500*pieces), z, log_a)
        if j == 180:
            assert abs(z+.7055) < 1e-13
        a, x = exp(log_a), abs(BETA-t)
        # These are derivatives of R by unit-normalized null vectors,
        # interpreted as one-sided limits at the centre.
        dm, dp = -cos(x+z)/cos(z), cos(x-z)/cos(z)
        if j == 650:
            assert x == 0 and dm == -1 and dp == 1
        rows.append((t, x, z, a, a*sin(x), dm, dp))
    return rows, z, log_a


def free_wave(t):
    # Direct d'Alembert integral of G', odd continuation. Include both
    # compensation pulses even though their complete integrals vanish.
    ans = []
    for side in (-1, 1):
        for centre, coeff in ((BETA, 1.), (BETA+3*E, -C)):
            low = max(-1., (SITE-t-side*centre)/E)
            high = min(1., (SITE+t-side*centre)/E)
            if low < high:
                ans.append(coeff*quad(derivative, low, high, 160))
    return fsum(ans)/2


def pulses(z, log_a):
    rows = []
    for j in range(-150, 451):
        p = j/100
        t = 2.12+p*E
        _, log_scale = move(2.12, t, z, log_a)
        norm = exp(log_scale)*sin(SITE)
        free = free_wave(t)/norm
        err = 550*E/norm
        rows.append((p, t, free, free-err, free+err))
    lower = min(x[3] for x in rows if 3.45 <= x[0] <= 3.55)
    upper = max(x[4] for x in rows if .45 <= x[0] <= .55)
    assert upper < 0 < lower and lower-upper > .94
    print(f"Sampled envelope separation {(lower-upper):.9f}")
    return rows


def compare(name, header, expected):
    with (ROOT/f"parent-{name}.csv").open(newline="") as stream:
        source = csv.reader(stream)
        fields = next(source)
        assert fields == header.split()
        actual = [tuple(map(float, row)) for row in source]
    assert len(expected) == len(actual)
    err = 0.
    for row, ref in zip(actual, expected):
        assert len(ref) == len(row) == len(fields)
        for key, val, target in zip(fields, row, ref):
            diff = abs(val-target)
            tol = 5e-10 if name == "axis" and .35 < row[0] < .36 else 2e-10
            assert diff < tol, (name, key, row[0], val, target, diff)
            err = max(err, diff)
    print(f"parent-{name}: {len(actual)} rows, max absolute difference {err:.4g}")


def main():
    certificate()
    charge()
    rows, z, log_a = ray()
    compare("axis", "eta xi Z a R minus plus", rows)
    compare("pulse", "phase eta free lo hi", pulses(z, log_a))


if __name__ == "__main__":
    main()
