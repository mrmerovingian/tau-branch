"""Independent quadrature of the detector geodesic in transition-signal §5."""

from csv import DictReader
from math import asinh, cos, exp, fsum, hypot, isclose, log10, sin, sinh, sqrt
from pathlib import Path

DATA = Path(__file__).resolve().parents[1] / "data"
TARGET = 3 / (32 * 512)
C = 0.01


def step(z):
    if z <= 0:
        return 0.0
    if z >= 1:
        return 1.0
    q = 1 / z - 1 / (1 - z)
    e = exp(-abs(q))
    return (e if q > 0 else 1) / (1 + e)


def polar_rhs(t, theta, log_rho):
    # Integrate polar variables from the bounce instead of evolving (r, Theta).
    p = (0.5 * t * (1 - step((t - 0.50) / 0.10))
         + 0.65 * step((t - 0.75) / 0.05) * (1 - step((t - 1.05) / 0.05)))
    k = C * (exp(log_rho) * cos(theta)) ** 4
    return (1 + p * sin(2 * theta) - k * cos(theta) ** 2,
            -p * cos(2 * theta) - 0.5 * k * sin(2 * theta))


def background(n):
    h = 0.05 / n
    theta = log_rho = 0.0
    early = []
    for j in range(22 * n):
        t = j * h
        a, b = polar_rhs(t, theta, log_rho)
        u, v = polar_rhs(t + h/2, theta + a*h/2, log_rho + b*h/2)
        y, z = polar_rhs(t + h/2, theta + u*h/2, log_rho + v*h/2)
        c, d = polar_rhs(t + h, theta + y*h, log_rho + z*h)
        theta += h * (a + 2*u + 2*y + c) / 6
        log_rho += h * (b + 2*v + 2*z + d) / 6
        if j+1 >= 17*n:  # 0.85 <= eta <= 1.10
            early.append(exp(log_rho) * cos(theta))
    # E = H_inf^2 = H^2 + r^2 - c r^6/3 on the canonical end.
    return early, exp(2 * log_rho) - C * early[-1]**6 / 3


def simpson(values, h):
    assert len(values) % 2 == 1
    return h * (values[0] + values[-1] + 4 * fsum(values[1:-1:2])
                + 2 * fsum(values[2:-1:2])) / 3


def gap(x):
    # 1 - beta, stable even for relativistic peculiar momentum x.
    g = hypot(1.0, x)
    return 1 / (g * (g + x))


def solve(n):
    early, energy = background(n)
    rc = early[-1]
    m = 16*n

    def hubble(r):
        return sqrt(energy - r*r + C*r**6 / 3)

    end = 1.10 + simpson([1 / hubble(rc*j/m) for j in range(m+1)], rc/m)

    def lag(p):
        first = simpson([gap(p*r) for r in early], 0.05/n)
        # u = asinh(p*r) concentrates nodes at r=0, eta=T.
        # (1 - tanh u) dr = exp(-u) du / p.
        h = asinh(p*rc) / m
        last = simpson([exp(-j*h) / hubble(sinh(j*h)/p) for j in range(m+1)], h)
        return first + last/p

    lo, hi = 1.0, 12000.0
    assert lag(lo) > TARGET > lag(hi)
    for _ in range(48):
        mid = (lo + hi) / 2
        if lag(mid) > TARGET:
            lo = mid
        else:
            hi = mid
    p = (lo + hi) / 2
    x = p * early[0]
    assert abs(lag(p) - TARGET) < 1e-17
    return end, sqrt(energy), early[0], p, hypot(1, x), gap(x)


def table(name):
    with (DATA / f"transition{name}.csv").open(encoding="utf-8", newline="") as f:
        return [{k: float(v) for k, v in row.items()} for row in DictReader(f)]


def main():
    approx, refined = solve(128), solve(256)
    for a, b in zip(approx, refined):
        assert isclose(a, b, rel_tol=5e-12), (a, b)

    end, hinf, r0, p, gamma, deficit = refined
    ends, = table("-ends")
    start, = [row for row in table("") if row["eta"] == 0.85]
    boost = table("-boost")
    observed = (ends["T"], ends["Hinf"], start["r"], boost[0]["p"],
                boost[0]["gamma"], boost[0]["gap"])
    for a, b in zip(refined, observed):
        assert isclose(a, b, rel_tol=1e-10), (a, b)
    assert isclose(boost[0]["remaining"], end-0.85, rel_tol=1e-12)
    assert boost[0]["slip"] == 0 and len(boost) >= 2

    # The gap increases as r decreases. Its interval mean follows from
    # the tabulated change in slip (in shell widths), including the last
    # unsampled segment up to T where the total slip equals 3/32.
    final = {"remaining": 0.0, "gamma": 1.0, "gap": 1.0, "slip": TARGET*512}
    for row, nxt in zip(boost, boost[1:] + [final]):
        dt, g = row["remaining"], row["gamma"]
        assert dt > nxt["remaining"] and g > nxt["gamma"]
        assert isclose(row["p"], p, rel_tol=1e-10)
        assert abs(row["decades"] - log10(boost[0]["remaining"]/dt)) < 1e-11
        assert isclose(row["gap"], gap(sqrt((g-1)*(g+1))), rel_tol=2e-10)
        mean = (nxt["slip"] - row["slip"]) / (512*(dt-nxt["remaining"]))
        assert row["gap"] < mean < nxt["gap"]

    print(f"p*={p:.9f}, gamma_d={gamma:.9f}, 1-beta_d={deficit:.11e}, "
          f"a_d={1/r0:.8f}, H_inf={hinf:.10f}, {len(boost)} samples OK")


if __name__ == "__main__":
    main()
