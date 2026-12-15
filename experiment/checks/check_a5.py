"""One-core A5 control with three independently specified backgrounds. Python 3.10+."""
from functools import lru_cache
from math import asinh, cos, exp, log, pi, sin, sinh, sqrt, tanh
import csv
import sys

U, V = 0.6, 0.2
ROOT2, ROOT3, S0 = sqrt(2), sqrt(3), asinh(1)
CASES = ("de_sitter", "static_scalar", "flat_scalar")
# Positive nodes and weights for 12-point Gauss-Legendre quadrature.
GL = ((.1252334085114689, .2491470458134028),
      (.3678314989981802, .2334925365383548),
      (.5873179542866175, .2031674267230659),
      (.7699026741943047, .1600783285433462),
      (.9041172563704749, .1069393259953184),
      (.9815606342467192, .04717533638651183))


def scale(t):
    return sinh(S0 + ROOT3*t)**(1/3)


def integral(t, power, segments=1):
    b = t / (2*segments)
    return b * sum(w * (scale(b*(2*j+1-x))**power + scale(b*(2*j+1+x))**power)
                   for j in range(segments) for x, w in GL)


def invert(distance, power):
    t = distance
    for _ in range(6):
        t -= (integral(t, power)-distance) / scale(t)**power
    assert abs(integral(t, power, 2)-distance) < 5e-14
    return t


@lru_cache(None)
def axis(w):
    t = invert(w/ROOT2, 1)
    return integral(t, -1), scale(t)


@lru_cache(None)
def reference(case, u, v):
    """Return (r, log(c), phi) with c=1 on the two initial null axes."""
    if case == "de_sitter":
        a, p = .7, .2
        d = (a*a/3-1) / (2*p)
        z = u*v/6
        return (a*(1+z)+p*u+d*v)/(1-z), -2*log(1-z), 0.
    if case == "static_scalar":
        return ROOT2*sin(pi/4+(v-u)/2), 0., (u+v)/ROOT2
    if case != "flat_scalar":
        raise ValueError(case)
    eu, au = axis(u)
    ev, av = axis(v)
    t = invert(eu+ev, -1)
    a = scale(t)
    phi = sqrt(2/3)*log(tanh((S0+ROOT3*t)/2)/tanh(S0/2))
    return a*(.7+ev-eu), 2*log(a/(au*av)), phi


def mixed(r, h, ru, rv, pu, pv, feedback=True):
    """Mixed derivatives of r, h=log(c), phi for Lambda=1."""
    c = exp(h)
    return ((c*(r*r-1)-2*ru*rv)/(2*r),
            (c+2*ru*rv)/(r*r) - (pu*pv if feedback else 0.),
            -(ru*pv+rv*pu)/r)


def check_local():
    for u, v in ((0., 0.), (U, 0.), (0., V), (U/3, V/2), (U, V)):
        for case in CASES:
            r, h, phi = reference(case, u, v)
            c = exp(h)
            if not u or not v:
                assert abs(h) < 2e-14
            if case == "de_sitter":
                ru = (.2+v*(.7+r)/6)/(1-u*v/6)
                rv = ((.7**2/3-1)/.4+u*(.7+r)/6)/(1-u*v/6)
                pu = pv = 0.
                exact = c*r/3, c/3, 0.
            elif case == "static_scalar":
                rv = cos(pi/4+(v-u)/2)/ROOT2
                ru, pu, pv = -rv, 1/ROOT2, 1/ROOT2
                exact = r/4, 0., 0.
            else:
                eu, au = axis(u)
                ev, av = axis(v)
                a = r / (.7+ev-eu)
                H, Hdot, phidot = sqrt((1+a**-6)/3), -a**-6, ROOT2/a**3
                ru, rv = a*(H*r-1)/(ROOT2*au**2), a*(H*r+1)/(ROOT2*av**2)
                pu, pv = a*phidot/(ROOT2*au**2), a*phidot/(ROOT2*av**2)
                exact = (c*r*(H*H+Hdot/2), c*(H*H+Hdot), -c*H*phidot)
                assert abs(Hdot + phidot**2/2) < 1e-14
            got = mixed(r, h, ru, rv, pu, pv)
            assert max(abs(x-y) for x, y in zip(got, exact)) < 2e-13


def solve(case, n, feedback=True):
    """Midpoint update with local Picard iteration and two grid rows."""
    du, dv = U/n, V/n
    row = [reference(case, 0., j*dv) for j in range(n+1)]
    err = [0., 0., 0.]
    for i in range(1, n+1):
        new = [reference(case, i*du, 0.)]
        for j in range(1, n+1):
            a, b, d = row[j-1], new[-1], row[j]
            base = tuple(b[k]+d[k]-a[k] for k in range(3))
            e = base
            for _ in range(5):
                r = (a[0]+b[0]+d[0]+e[0])/4
                h = (a[1]+b[1]+d[1]+e[1])/4
                ru = (b[0]-a[0]+e[0]-d[0])/(2*du)
                rv = (d[0]-a[0]+e[0]-b[0])/(2*dv)
                pu = (b[2]-a[2]+e[2]-d[2])/(2*du)
                pv = (d[2]-a[2]+e[2]-b[2])/(2*dv)
                x, y, z = mixed(r, h, ru, rv, pu, pv, feedback)
                e = base[0]+du*dv*x, base[1]+du*dv*y, base[2]+du*dv*z
            new.append(e)
            if i % (n//8) == j % (n//8) == 0:
                want = reference(case, i*du, j*dv)
                for k in range(3):
                    err[k] = max(err[k], abs(e[k]-want[k]))
        row = new
    return row[-1], err


def main():
    check_local()
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow("case n r h phi ref_r ref_h ref_phi max_dr max_dh max_dphi".split())
    for case in CASES:
        prev = None
        for n in (16, 32, 64, 128):
            value, err = solve(case, n)
            target = reference(case, U, V)
            out.writerow([case, n, *(format(z, ".13g") for z in (*value, *target, *err))])
            if prev is not None:
                for old, new in zip(prev, err):
                    if max(old, new) > 1e-10:
                        assert 3.7 < old/new < 4.3, (case, n, old, new)
            prev = err
        assert max(err) < 2e-5
    # Negative control. Suppress the scalar product in h_uv only.
    value, err = solve("static_scalar", 64, False)
    assert value[1] > .05
    target = reference("static_scalar", U, V)
    out.writerow(["missing_feedback", 64, *(format(z, ".13g") for z in (*value, *target, *err))])


if __name__ == "__main__":
    main()
