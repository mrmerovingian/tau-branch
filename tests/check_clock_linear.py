"""Independent linear-limit traces from (U,q), without a double-null metric solve.

Run with NumPy and Python 3. No SciPy needed. See notes/clock-orbits.md
and tests/check_sign_linear.py for the fixed-background scalar transport law.
No C++ output is used to set the observation events or drive the reference.
"""
import csv
import math
from pathlib import Path

import numpy as np

from check_sign_linear import I, M, bump, derivative, initial_q, primitive


TRACKS = Path(__file__).resolve().parents[1]/"data"/"clock-tracks.csv"
D = 1/8
NTRACK = 257
GRIDS = (512, 1024, 2048, 4096)


def x0(r):
    return (1.75*np.log(2*np.abs(r-1)) - 2.8*np.log(2*np.abs(2-r))
            + 1.05*np.log((r+3)/4.5))


def f(r):
    return (r-1)*(2-r)*(r+3)/(7*r)


def orbit(j, degree):
    """Invert the smooth proper-time integral at equally spaced clock ticks."""
    a, center = (1, 40/41) if j < 0 else (2, 5)
    roots, weights = np.polynomial.legendre.leggauss(degree)

    def speed(y, side):
        r = a+side*j*y*y
        return 2*np.sqrt(7*r/((1+side*y*y)*(r+3)))

    def travel(y, side):
        # side=+1 gives proper time, side=-1 initial distance from the turn.
        return y*(speed(y[..., None]*((1+roots)/2), side) @ weights)/2

    # U=t-j x0(r) increases on the E=0 geodesic t=j x0(center).
    lo, hi = ((.05, .35) if j < 0 else (1., 2.5))
    low, high = np.full(2, lo), np.full(2, hi)
    for _ in range(52):
        y = (low+high)/2
        U = j*(x0(center)-x0(a+j*y*y))
        before = U < np.array([-D, D])
        low, high = np.where(before, y, low), np.where(before, high, y)
    tau = np.linspace(*travel(y, 1), NTRACK)
    y = np.linspace(*y, NTRACK)
    for _ in range(6):
        y -= (travel(y, 1)-tau)/speed(y, 1)
    assert np.max(np.abs(travel(y, 1)-tau)) < 1e-13
    r = a+j*y*y
    foot = x0(r)-x0(center)
    U = -j*foot
    assert np.all(np.diff(U) > 0) and max(abs(U[0]+D), abs(U[-1]-D)) < 5e-14

    # The other ray meets the neighboring copy, whose initial field vanishes.
    def start(values):
        radius = np.array([1/initial_q(v) for v in values])
        return travel(np.sqrt(abs(radius-a)), -1), np.sqrt(f(radius)/(-f(r)))

    R, dR = start(foot)
    L, dL = start(foot+2*x0(center))
    dr = j*np.sqrt(-f(r))
    return dict(tau=tau, r=r, x0=foot, R=R, L=L, r_R=dr/(2*dR),
                r_L=dr/(2*dL), dR_dtau=dR)


def trace(j, obs, n):
    """Classical RK4 on an outgoing/ingoing null-coordinate grid.

    The moving left endpoint q0(U) is on the Cauchy surface. The fixed
    right endpoint extends past all observers, so the characteristics
    there are outflow. Interpolate p=r phi/A in q only. Stop each RK
    integration at the desired U, never interpolate across the front in U.
    """
    q_end = 1.04 if j < 0 else .17
    y = np.arange(n+1)/n

    def rhs(u, p):
        q0 = initial_q(-j*u)
        span = q_end-q0
        q = q0 + span*y
        B = (q-1)*(2*q-1)*(3*q+1)/7
        advection = j*((1-y)*B[0]-B/2)/span
        result = (10*bump(-10*j*u)/I + j*M*span*primitive(q*p, n)
                  - advection*derivative(p, n))
        result[0] = 0.
        return result

    U = -j*obs["x0"]
    ans = np.zeros(NTRACK)
    p = np.zeros(n+1)
    last = -.1
    for i, u in enumerate(U):
        if u <= -.1:
            continue
        steps = max(1, math.ceil(2*n*(u-last)))
        h = (u-last)/steps
        for t in range(steps):
            v = last+t*h
            d1 = h*rhs(v, p)
            d2 = h*rhs(v+h/2, p+d1/2)
            d3 = h*rhs(v+h/2, p+d2/2)
            d4 = h*rhs(v+h, p+d3)
            p += (d1+2*d2+2*d3+d4)/6
        last = u
        qd = 1/obs["r"][i]
        q0 = initial_q(-j*u)
        index = n*(qd-q0)/(q_end-q0)
        mid = int(index)
        t = index-mid
        assert 1 <= mid <= n-2
        # Cubic interpolation at the independently computed observer radius.
        ans[i] = qd*((1-t)*(2-t)*((1+t)*p[mid]/2-t*p[mid-1]/6)
                    + (1+t)*t*((2-t)*p[mid+1]/2-(1-t)*p[mid+2]/6))
    return ans


def rows(direction):
    with TRACKS.open(encoding="utf-8", newline="") as stream:
        selected = [row for row in csv.DictReader(stream)
                    if row["direction"] == direction and row["profile"] == "single"
                    and float(row["A"]) == 0 and int(row["N"]) == 2048]
    assert [int(row["i"]) for row in selected] == list(range(NTRACK))
    return {k: np.array([float(row[k]) for row in selected])
            for k in selected[0] if k not in ("direction", "profile")}


def main():
    if not __debug__:
        raise RuntimeError("Run without -O.")
    assert 1.20690032243 < I < 1.20690032245
    for direction, j in (("in", -1), ("out", 1)):
        obs, coarse = orbit(j, 48), orbit(j, 24)
        target = rows(direction)
        # r_L is interpolated linearly in L by the C++ solver. The remaining
        # orbit diagnostics use the continuous metric or cubic interpolation.
        tol = dict(tau=2e-13, r=2e-11, x0=1e-10, R=3e-11, L=3e-11,
                   r_R=2e-11, r_L=2e-7 if j < 0 else 2e-6, dR_dtau=1e-10)
        for key, atol in tol.items():
            refinement = np.max(np.abs(obs[key]-coarse[key]))
            assert refinement < 1e-12, (direction, key, refinement)
            errors = np.abs(obs[key]-target[key])
            assert errors.max() < atol, (direction, key, errors.max(), errors.argmax())

        fields = [trace(j, obs, n) for n in GRIDS]
        changes = [np.max(abs(b-a)) for a, b in zip(fields, fields[1:])]
        assert changes[0] > changes[1] > changes[2] and changes[-1] < 2e-9, changes
        assert changes[-1] < .2*changes[-2]
        # Regression tolerances, not interval error bounds. At A=0 the last
        # C++ grid changes (1024 -> 2048) are 3.62e-5 and 7.11e-6. Allow
        # slightly less than a quarter of each change, above the roughly
        # one-seventh expected with third-order convergence.
        error = abs(fields[-1]-target["phi_over_A"])
        assert error.max() < (8e-6 if j < 0 else 1.6e-6), (direction, error.max())
        print(f"{direction}: {NTRACK} ticks, max |dr|={max(abs(obs['r']-target['r'])):.3g}, "
              f"|dx0|={max(abs(obs['x0']-target['x0'])):.3g}, "
              f"|d(phi/A)|={error.max():.6g} at i={error.argmax()}, "
              f"independent grid change={changes[-1]:.3g}")


if __name__ == "__main__":
    main()
