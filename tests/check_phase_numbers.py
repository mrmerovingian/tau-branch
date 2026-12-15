"""Independent high-precision profile check (mpmath).

python3 -B tests/check_phase_numbers.py
Use --profiles-only to check the numerical formulas before CSV export.
The numerical comparisons are not interval proofs of the field equations.
"""

import argparse
import csv
from pathlib import Path

from mpmath import mp


mp.dps = 70
BETA = mp.mpf(1) / 10
EDGE = (9 - mp.sqrt(65)) / 4
CHECK = (0, 1, 8, 24, 128, 512)
TABLE = Path(__file__).resolve().parents[1] / "data" / "phase-strata.csv"


def close(x, y, name, tol="1e-44"):
    err = abs(mp.mpf(x) - mp.mpf(y))
    if not err <= mp.mpf(tol):
        raise AssertionError(f"{name}: {x} vs {y}, error {err} > {tol}")


def f(w):
    if not w:
        return mp.one
    z = mp.sqrt(abs(w))
    angle = mp.atanh(z) if w > 0 else mp.atan(z)
    return 1 - BETA + BETA/2 * (3*angle/z - 1/(1-w))


def j(w):
    """(f^-4-1)/w^2. Factor the removable zero before integration."""
    if abs(w) < mp.mpf("0.05"):
        # (1-f)/w² = beta * integral_0^1 v^4/(1-w v^2)^2 dv.
        h = BETA/5 * mp.hyp2f1(2, mp.mpf("2.5"), mp.mpf("3.5"), w)
        u = 1 - h*w*w
        return h * (1+u) * (1+u*u) / u**4
    return (1/f(w)**4 - 1) / w**2


def constants():
    kinf = mp.quad(lambda w: j(-w), [0, 1, mp.inf])

    def point_root(u):
        # B evaluated via the reciprocal radius u = 1/z.
        return mp.quad(lambda v: 2*v/f(-1/v**2)**4, [0, u]) - 1

    def line_root(w):
        return 1 - w*(4 + mp.quad(j, [0, w]))

    zh = 1/mp.findroot(point_root, ("0.8", 1))
    wh = mp.findroot(line_root, ("0.23", "0.25"))
    assert 1 < zh < 2 and 0 < wh < mp.mpf("0.25")
    close(1/zh**2 - 1 + kinf - mp.quad(lambda w: j(-w), [0, zh**2]),
          0, "B(z_h)")
    close(line_root(wh), 0, "A(w_h)")
    close(2*(1+EDGE**2) - 9*EDGE, 0, "L(c_inf)")
    for name, value, expected in (
        ("K_inf", kinf, ".141561696233968845499727367796008732404577662765"),
        ("z_h", zh, "1.048837248177736267154717246586580853624497174015"),
        ("w_h", wh, ".248490247467700558565699057106227607339450223570"),
        ("c_inf", EDGE, ".234435562925362586908346692424057217216400923598"),
    ):
        close(value, expected, name)
        print(name, mp.nstr(value, 49))
    return wh


def radial_field(w):
    """Direct quadrature in w, used only at the selected check points."""
    def slope(u):
        return mp.sqrt(2*BETA/(f(u)*(1-u)**3))
    return mp.quad(slope, [0, -1, w] if w < -1 else [0, w])


def radial_profiles(wh):
    # In t=(1-w)^(-1/2), dpsi/dt=sqrt(8 beta/f). The two profiles
    # follow the same smooth primitive, with opposite signs.
    nodes, weights = mp.gauss_quadrature(32, "legendre")
    rule = list(zip(nodes, weights))

    def panel(lo, hi):
        mid, half = (lo+hi)/2, (hi-lo)/2
        return half * mp.fsum(weight * mp.sqrt(8*BETA/f(1-(mid+half*x)**(-2)))
                              for x, weight in rule)

    def primitive(grid):
        # Integrate successive short intervals, including the tail to t=0.
        prev, val = mp.one, mp.zero
        for t in grid:
            val += panel(prev, t)
            yield val
            prev = t

    result = {}
    for name, offset, sign in (("point", mp.zero, -1), ("line", wh, 1)):
        ws = [offset - (mp.mpf(i)/8)**2 for i in range(513)]
        ts = [1/mp.sqrt(1-w) for w in ws] + [mp.zero]
        values = [sign*y for y in primitive(ts)]
        for i in CHECK:
            close(values[i], sign * radial_field(ws[i]), (name, i))
        result[name] = values
    # Integrate z directly with z=tan(theta) for the infinite endpoint.
    infinity = mp.quad(lambda theta: mp.sqrt(8*BETA/f(-mp.tan(theta)**2))
                       * mp.sin(theta), [0, mp.pi/2])
    close(result["point"][-1], infinity, "point infinity")
    close(result["line"][-1], -infinity, "line infinity")
    return result


def plane_profiles():
    # L(c)=(2/3)(EDGE-c)(EDGE+gap-c). Invert z without squaring
    # across the branch c>EDGE. The map is increasing on [-1,EDGE).
    gap = mp.sqrt(65)/2
    axis_term = mp.asinh(mp.sqrt((EDGE+1)/gap))
    values = []
    for i in range(513):
        z = mp.mpf(i)/8
        lo, hi = -mp.one, EDGE
        if i:
            for _ in range(185):
                c = (lo+hi)/2
                if 1-c**2 < (z*(2*(1+c**2)/3 - 3*c))**2:
                    lo = c
                else:
                    hi = c
        c = lo
        value = 2*mp.sqrt(6) * (axis_term - mp.asinh(mp.sqrt((EDGE-c)/gap)))
        if i in CHECK:
            close(mp.sqrt(1-c**2), z*(2*(1+c**2)/3 - 3*c), ("z", i))
            close(value, mp.quad(lambda v: 2/mp.sqrt(2*(1+v**2)/3 - 3*v),
                                 [-1, c]), ("plane", i))
        values.append(value)
    values.append(2*mp.sqrt(6)*axis_term)
    close(values[-1], mp.sqrt(6)*mp.acosh(13/mp.sqrt(65)), "plane infinity")
    return values


def compare(profiles):
    expected = {(name, mp.mpf(i)/8) for name in profiles for i in range(513)}
    worst = mp.zero
    with TABLE.open(encoding="utf-8", newline="") as stream:
        rows = csv.DictReader(stream)
        assert rows.fieldnames == ["geometry", "z", "field", "limit", "axis", "normalized"]
        for row in rows:
            name, z = row["geometry"], mp.mpf(row["z"])
            assert (name, z) in expected, ("duplicate or unknown", name, z)
            expected.remove((name, z))
            values = profiles[name]
            axis, field, limit = values[0], values[int(8*z)], values[-1]
            normalized = (field-limit)/(axis-limit)
            for col, ref in (("field", field), ("limit", limit), ("axis", axis),
                             ("normalized", normalized)):
                close(row[col], ref, (name, z, col), "1e-10")
                worst = max(worst, abs(mp.mpf(row[col])-ref))
    assert not expected, ("missing", len(expected))
    print("1539 rows checked, max absolute error", mp.nstr(worst, 8))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--profiles-only", action="store_true")
    args = parser.parse_args()
    profiles = radial_profiles(constants())
    profiles["plane"] = plane_profiles()
    for name, values in profiles.items():
        sign = mp.sign(values[-1]-values[0])
        assert all(sign*(y-x)>0 for x, y in zip(values, values[1:]))
        for i in (*CHECK, -1):
            z = mp.mpf(i)/8 if i >= 0 else mp.inf
            print(name, z, mp.nstr(values[i], 48))
    if not args.profiles_only:
        compare(profiles)


if __name__ == "__main__":
    main()
