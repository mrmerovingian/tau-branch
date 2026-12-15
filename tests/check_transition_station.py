"""Check the late stationary detectors independently of the evolution code.

The wave and cone inequalities use fractions. The physical radii and
distances are numerical checks conditional on the tabulated background.
"""

from csv import DictReader
from fractions import Fraction as F
from math import isclose, pi
from pathlib import Path

DATA = Path(__file__).resolve().parents[1] / "data"
ELL = F(1, 512)
LAUNCH = F("1.20")
FIELDS = "h eta xlo xhi a width_start width_read margin".split()


def rows(name):
    with (DATA / name).open(encoding="utf-8", newline="") as f:
        return list(DictReader(f))


def check_wave():
    # The expanded strip ends where the opposite pulse begins. Its
    # maximum intersection length with each Duhamel slice is 2*ell.
    b = 2 + F(".65")**2 + F(".01")
    q = ELL * (F("1.55") * (b + 2*F("2.4")**2)
               + F(".25") * (b + 2*F("7.3")**2) + 3)
    assert 0 < q < F(".102")
    # All upper-strip triangles include the half-width plateau of F.
    sine_floor = 1 - F(".80")**2/2
    assert sine_floor**2 / (4*(sine_floor+ELL)) > F(".16")
    assert (1 - q/(1-q)) * F(".16") > F(".12")
    # Lower estimate for H at eta=1.10, followed by H' > 0.
    theta = F(".99") * F("1.10")
    assert (1-F(".3175")-F(".011")) * (theta-theta**3/6) > F(".55")
    # Even the closest start is outside the wavefront at launch.
    assert F("1.25") + F(".70") - 2*ELL > F("1.001") * (LAUNCH + F(".70"))
    # No reflected copy enters from the poles before the final time.
    assert F("1.57") + F(".80") - ELL > F("1.46") + F(".70")
    assert F(".80") + 2*ELL < F("1.57")
    return q


def tail_bounds(h, hinf):
    # r(T-h) = Hinf*sin(h) + c int_0^h sin(h-s) r(T-s)^5 ds.
    # Monotonicity of H gives r(T-s) <= Hinf*s. Bound the integral
    # by c*Hinf^5*h^7/42 and use the alternating series for sin.
    upper = h - h**3/6 + h**5/120
    rlo = hinf * (upper - h**7/5040)
    rhi = hinf * upper + F(".01") * hinf**5 * h**7/42
    assert rhi >= rlo > F(".55")*h
    return 1/rhi, 1/rlo


def main():
    q = check_wave()
    end, = rows("transition-ends.csv")
    t, hinf = F(end["T"]), F(end["Hinf"])
    assert F("1.25") < t < F("1.46")
    launch, = [r for r in rows("transition.csv") if F(r["eta"]) == LAUNCH]
    a_start = 1 / F(launch["r"])
    a_min, a_max = tail_bounds(t-LAUNCH, hinf)
    assert a_min <= a_start <= a_max

    table = rows("transition-station.csv")
    assert len(table) == 91 and list(table[0]) == FIELDS
    xi_i = pi/2 + 0.80
    for i, row in enumerate(table):
        h = (10+i)*ELL/160
        eta = t - h
        assert LAUNCH < eta < t
        # In the triangle ending at x, v spans [x+T+.70-2h,x+T+.70].
        # Saturating the two strip constraints fixes both extreme starts.
        width = (90-i)*ELL/80
        assert width == 5*ELL/4 - 2*h >= 0
        xlo, xhi = float(row["xlo"]), float(row["xhi"])
        assert 0 < xlo <= xhi < xi_i
        assert (xlo == xhi) == (i == 90)
        assert abs(xlo + float(eta-h) + .70 - xi_i + float(ELL/4)) < 2e-15
        assert abs(xhi + float(eta+h) + .70 - xi_i - float(ELL)) < 2e-15
        assert abs(xhi-xlo-float(width)) < 2e-15

        # Uniform transfer error in u_A, independent of h.
        margin = F(".032")*h*ELL
        linear = F(".12")*F(2, 3)*F(".55")*h*ELL
        assert linear - F(".0007")*ELL**2 > margin > 0
        for field, value in (("h", h), ("eta", eta), ("margin", margin)):
            assert isclose(float(row[field]), float(value), rel_tol=2e-15), (i, field)

        a_min, a_max = tail_bounds(h, hinf)
        for key, low, high in (("a", a_min, a_max),
                               ("width_start", width*a_start, width*a_start),
                               ("width_read", width*a_min, width*a_max)):
            # Allow rounding in the background and coordinate differences.
            value = float(row[key])
            assert float(low)*(1-1e-10) <= value <= float(high)*(1+1e-10), (i, key)

    print(f"{len(table)} stationary starts OK, q <= {float(q):.12f}, "
          f"margin/A from {table[0]['margin']} to {table[-1]['margin']}")


if __name__ == "__main__":
    main()
