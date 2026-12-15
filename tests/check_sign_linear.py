"""Independent A=0 amplitude test. Run python3 -B tests/check_sign_linear.py with NumPy.

The target is p = d(r*phi)/dA at A=0 for the positive pulse. The actual
field vanishes at A=0. This checks the linear limit of the two C++ rays
without evolving the double-null metric, its auxiliary variables, or the
scalar by the C++ characteristic stencil. See notes/horizon-record.md §2.

Take s=+1 on the outgoing ray and s=-1 on the ingoing one, U=t-s*x0,
q=1/r, B=H^2-q^2+2 M q^3. The fixed-background scalar equation reads

    d_q (p_U - s B p_q/2) = s M q p.

The initial slice t=0 has q=q0(U), x0(1/q0)=-s U, q0'=-s B(q0).
Here p=0 and p_U at fixed q is h(-s U). Differentiating p(U,q0(U))=0
fixes the integration constant. Thus

    p_U - s B p_q/2 = h(-s U)/2 + s M int_[q0,q] z p(U,z) dz.

Start at U=-1/10 with zero field by finite propagation speed. Regularity
of this equation permits evaluation at q=0 or q=1.02, even though the
static time coordinate does not extend there. At q=0, p is the leading
coefficient of the field in this conformal gauge, not a detector reading.
The grid comparison is a numerical diagnostic, not an error certificate.
"""

import csv
import math
from pathlib import Path

import numpy as np


TABLE = Path(__file__).resolve().parents[1] / "data" / "sign-flow.csv"
M = 3 / 7
LABEL = 3 / 16
TOL = 2e-7
GRIDS = (512, 1024, 2048, 4096)


def initial_q(x):
    """Invert the normalized tortoise coordinate on 1 < r < 2."""
    lo, hi = 1.0, 2.0
    for _ in range(51):
        r = (lo + hi) / 2
        xr = (7 / 4 * math.log(2 * (r - 1)) - 14 / 5 * math.log(2 * (2 - r))
              + 21 / 20 * math.log(2 * (r + 3) / 9))
        if xr < x:
            lo = r
        else:
            hi = r
    return 1 / r


def bump(u):
    return math.exp(-u * u / (1 - u * u)) if abs(u) < 1 else 0.0


# Normalize h(x)=20 b(10x)/I independently of constants in the solver.
I = math.fsum(bump(j / 4096) for j in range(-4096, 4097)) / 4096


def primitive(z, n):
    """Integral from y=0 to each node. Integrate the local cubic on every cell."""
    areas = np.empty_like(z)
    areas[0] = 0.0
    areas[1] = 9*z[0] + 19*z[1] - 5*z[2] + z[3]
    areas[2:-1] = 13*(z[1:-2] + z[2:-1]) - (z[:-3] + z[3:])
    areas[-1] = 9*z[-1] + 19*z[-2] - 5*z[-3] + z[-4]
    return np.cumsum(areas) / (24 * n)


def derivative(p, n):
    """Five-point d/dy, shifted near edges. The left state is prescribed."""
    d = np.empty_like(p)
    d[0] = 0.0  # unused, p(U,0) in y coordinates is identically zero
    d[1] = -3*p[0] - 10*p[1] + 18*p[2] - 6*p[3] + p[4]
    d[2:-2] = (p[:-4] - p[4:]) + 8*(p[3:-1] - p[1:-3])
    d[-2] = 3*p[-1] + 10*p[-2] - 18*p[-3] + 6*p[-4] - p[-5]
    d[-1] = 25*p[-1] - 48*p[-2] + 36*p[-3] - 16*p[-4] + 3*p[-5]
    return d * (n / 12)


def reference(s, q_end, n):
    """Method of lines on y=(q-q0)/(q_end-q0), integrated by classical RK4."""
    y = np.arange(n + 1) / n

    def rhs(u, p):
        q0 = initial_q(-s * u)
        span = q_end - q0  # signed Jacobian, negative on the outgoing branch
        q = q0 + span * y
        b = (1 - 7*q*q + 6*q*q*q) / 7
        speed = s * ((1 - y)*b[0] - b/2) / span
        source = 10 * bump(-10 * s * u) / I
        result = source + s*M*span*primitive(q*p, n) - speed*derivative(p, n)
        result[0] = 0.0
        return result

    start = -0.1
    steps = n // 2
    dt = (LABEL - start) / steps
    p = np.zeros(n + 1)
    for i in range(steps):
        u = start + i * dt
        k1 = dt * rhs(u, p)
        k2 = dt * rhs(u + dt/2, p + k1/2)
        k3 = dt * rhs(u + dt/2, p + k2/2)
        k4 = dt * rhs(u + dt, p + k3)
        p += (k1 + 2*k2 + 2*k3 + k4) / 6
    return float(p[-1])


def main():
    if not __debug__:
        raise RuntimeError("Run without -O.")
    assert 1.20690032243 < I < 1.20690032245
    with TABLE.open(encoding="utf-8", newline="") as stream:
        vacuum = [r for r in csv.DictReader(stream)
                  if float(r["A"]) == 0 and float(r["label"]) == LABEL]
    for name, s, q_end in (("out", 1, 0.0), ("in", -1, 51 / 50)):
        rows = [r for r in vacuum if r["direction"] == name]
        assert len(rows) >= 2 and all(float(r["q"]) == q_end for r in rows)
        best = max(rows, key=lambda r: int(r["N"]))
        estimates = [reference(s, q_end, n) for n in GRIDS]
        changes = [abs(a - b) for a, b in zip(estimates, estimates[1:])]
        assert changes[0] > changes[1] > changes[2] and changes[-1] < TOL, changes
        gap = abs(estimates[-1] - float(best["psi_over_A"]))
        assert gap < TOL, (name, best, estimates, gap)
        print(f"{name}: p={estimates[-1]:.12f}, refinement={changes[-1]:.3g}, "
              f"|p-p_CPP(N={best['N']})|={gap:.3g}")


if __name__ == "__main__":
    main()
