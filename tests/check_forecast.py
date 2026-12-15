"""Independent fixed-phase tests, no import of the analysis modules.

Reconstruct the GLS projection with the alternate Thomas solver. For each
irregularly sampled noise kernel, propagate stationary state innovations
backwards instead of accumulating covariance terms pair by pair.
"""
import csv
from decimal import Decimal
from math import exp, expm1, fsum, isclose, log, log1p, sqrt
from pathlib import Path
from random import Random

if __package__:
    from . import check_holdout as ref
else:
    import check_holdout as ref


DATA = Path(__file__).resolve().parents[1] / "data"
PHI = 73650


def read(key):
    with (DATA / ("forecast" + key + ".csv")).open() as f:
        return list(csv.DictReader(f))


def close(a, b):
    assert isclose(float(a), float(b), rel_tol=1.e-8, abs_tol=1.e-12), (a, b)


def coverage():
    with (DATA / "dense-observed.csv").open() as f:
        obs = list(csv.DictReader(f))
    cases = read("-coverage")
    assert len(cases) == 4
    for r in cases:
        ts = sorted((Decimal(v["hjd"])-2458000)*86400-PHI
                    for v in obs if v["band"] == r["band"])
        assert len(ts) == int(r["frames"])
        pairs = [(a, b) for a, b in zip(ts, ts[1:]) if 0 < b-a <= int(r["window"])]
        assert len(pairs) == int(r["pairs"])
        gaps = []
        for a, b in pairs:
            j = int(a/43200)
            assert j*43200 < a-15 < b+15 < (j+1)*43200
            gaps.extend((a-15-j*43200, (j+1)*43200-b-15))
        assert r["crossed"] == "0"
        close(min(gaps), r["clearance"])


def inner(x, y):
    return fsum(a*b for a, b in zip(x, y))


def covariance(weights, family, hours):
    n = len(weights)
    if family == "white":
        return [[sum(w*w for _, w in weights[i]) if i == j else 0.
                 for j in range(n)] for i in range(n)]
    # For Matérn-3/2 use state (f,tau*f'), with stationary covariance I.
    # Transitions A=e^-s [[1+s,s],[-s,1-s]]. OU needs only the first state.
    smooth = family == "smooth"
    out = [[0.]*n for _ in weights]
    x, y = [0.]*n, [0.]*n
    events = [(t, j, v) for j, data in enumerate(weights) for t, v in data]
    for k in range(len(events)-1, -1, -1):
        t, j, val = events[k]
        x[j] += val
        if k:
            s = (t-events[k-1][0])/(3600*hours)
            assert s > 0
            f = exp(-s)
            q = -expm1(-2*s)
            r = 2*s*f*f if smooth else 0.
            qxx, qxy, qyy = q-r*(1+s), r*s, q+r*(1-s)
        else:
            qxx, qxy, qyy = 1., 0., 1.
        for i in range(j, n):
            u, v = x[i]*qxx + y[i]*qxy, x[i]*qxy + y[i]*qyy
            for l in range(j, i+1):
                out[i][l] += u*x[l]+v*y[l]
        if k:
            for i in range(j, n):
                h = s*(x[i]-y[i]) if smooth else 0.
                x[i], y[i] = f*(x[i]+h), f*(y[i]+h)
    return [[out[max(i,j)][min(i,j)] for j in range(n)] for i in range(n)]


def factor(cov):
    lower, pivots = [], []
    for i in range(len(cov)):
        row = []
        for j in range(i):
            prod = sum(row[k]*pivots[k]*lower[j][k] for k in range(j))
            row.append((cov[i][j]-prod)/pivots[j])
        pivots.append(cov[i][i]-sum(c*c*p for c, p in zip(row, pivots)))
        lower.append(row+[1.])
    assert min(pivots) > 0
    return [[c*sqrt(p) for c, p in zip(row, pivots)] for row in lower]


def verify_spectra(idx, weights, a):
    models = {}
    factors = []
    for r in read("-kernels"):
        if int(r["idx"]) != idx:
            continue
        kind, hours = r["kind"], int(r["hours"])
        V = covariance(weights, kind, hours)
        L = factor(V)
        var = inner(a, [inner(v, a) for v in V])
        det = sum(log(v[-1]**2) for v in L)
        g = exp((det-9*log(var))/16)
        close(r["variance"], var)
        close(r["logdet"], det)
        close(r["g"], g)
        models[kind, hours] = V, L, var
        factors.append(g)
    assert len(models) == len(factors) == 6
    return min(factors), models


def signal(components, beta):
    # Direct partial-frame factor. Here beta is a fractional contrast.
    return [fsum(w*log1p(beta*f) for f, w in v) for v in components]


def test_target(data, idx, rows, base):
    _, groups = ref.designs(data, dict(base, idx=str(idx)))
    weights, z, roots = [], [], []
    for block in groups:
        score, info, coeffs, _ = block.fit(245)
        if info == 0:
            assert score == 0
            continue
        roots.append(sqrt(info))
        z.append(score/roots[-1])
        wt = {}
        for j, w in zip(block.ids, coeffs):
            for k, sign in ((j, 1), (j-1, -1)):
                t = block.data[k][0]["hjd"]
                wt[t] = wt.get(t, 0.)+sign*w/roots[-1]
        weights.append(sorted(wt.items()))
    assert len(z) == 9
    nrm = sqrt(inner(roots, roots))
    a = [c/nrm for c in roots]
    g, models = verify_spectra(idx, weights, a)

    def template(t):
        s = (t-PHI+100) % 86400
        return min(s, 200, max(0., 43400-s))/200

    comp = [[(template(t), w) for t, w in v if template(t) > 0] for v in weights]
    bound = sqrt(sum(sum(abs(w)*(1-f) for f, w in v)**2 for v in comp))

    def stats(beta=0., sign=1):
        v = [q+sign*c for q, c in zip(z, signal(comp, beta))]
        x = inner(v, a)
        r = sqrt((inner(v, v)-x*x)/8)
        return x/nrm, r/nrm, x/r

    b, se, t = stats()
    for r in (r for r in rows if int(r['idx']) == idx):
        m, rho = int(r["tests"]), int(r["rho"])
        assert int(r["d"]) == 9
        for key, v in (("info", nrm*nrm), ("b", b), ("se", se), ("t", t)):
            close(v, r[key])
        shape = g/sqrt(1+rho)
        close(shape, r["g"])
        critical = float(r["critical"])
        y = critical*shape
        # Exact df=8 Student tail, with x=sin(atan(t/sqrt(8))).
        x = y/sqrt(8+y*y)
        tail = .5-35/32*(x-x**3+3*x**5/5-x**7/7)
        close(tail*m, .05)
        close(nrm-(1+critical/sqrt(8))*bound, r["slack"])
        assert float(r["slack"]) > 0
        for key, sign in (("upper", -1), ("injection", 1)):
            alpha = float(r[key])
            assert alpha > 0 and sign*t < critical
            close(sign*stats(alpha, sign)[2], critical)

    if idx == 0:
        curve = read("-injection")
        assert len(curve) == 201
        for i, r in enumerate(curve):
            close(r["alpha"], i/10000)
            for key, val in zip(("b", "se", "t"), stats(i/10000)):
                close(val, r[key])
        return a, z, comp, models


def simulations(rows, a, z, components, models):
    limits = {(int(r["rho"]), int(r["tests"])): float(r["critical"])
              for r in rows if r["idx"] == "0"}
    amps = [0., .0005, .001, .002, .003, .005, .010, .020]
    signals = [signal(components, amp) for amp in amps]
    projected = [inner(v, a) for v in signals]
    runs = read("-power")
    assert len(runs) == 144
    expected = {(r["kind"], int(r["hours"]), int(r["rho"]), float(r["alpha"])): r
                for r in runs}
    for (kind, h), (V, L, var) in models.items():
        scale = sqrt((inner(z, z)-inner(a, z)**2)/(sum(V[j][j] for j in range(9))-var))
        counts = {(rho, amp): [0, 0, 0] for rho in (0, 1, 3) for amp in amps}
        rng = Random(330273)
        for _ in range(16384):
            gaussian = [rng.gauss(0., 1.) for _ in a]
            noise = [scale*inner(r, gaussian) for r in L]
            direction = inner(a, noise)
            common = scale*sqrt(var)*rng.gauss(0., 1.)
            for shift, v, amp in zip(projected, signals, amps):
                u = direction+shift
                residual = sqrt((fsum((x+y)**2 for x, y in zip(noise, v))-u*u)/8)
                for rho in (0, 1, 3):
                    out = counts[rho, amp]
                    t = (u+sqrt(rho)*common)/residual
                    out[0] += t > 1.8595480375228424
                    out[1] += t > limits[rho, 1]
                    out[2] += t > limits[rho, 1728]
        for (rho, alpha), v in counts.items():
            r = expected.pop((kind, h, rho, alpha))
            close(r["scale"], scale)
            assert int(r["trials"]) == 16384
            assert v == [int(r[k]) for k in ("naive", "fixed", "family")], (v, r)
    assert not expected


def main():
    coverage()
    data = ref.frames()
    base = ref.table("")[0]
    assert base["mode"] == "base" and base["i"] == "245"
    rows = read("")
    keys = {(int(r["idx"]), int(r["tests"]), int(r["rho"])) for r in rows}
    assert len(rows) == 72 and keys == {(i, m, h) for i in ref.SOURCES
                                        for m in (1, 6, 288, 1728) for h in (0, 1, 3)}
    for idx in ref.SOURCES:
        checked = test_target(data, idx, rows, base)
        if idx == 0:
            simulations(rows, *checked)
    print("Forecast OK: 271 same-band pairs, 36 covariance matrices, 72 limits, "
          "201 injection points and 144 simulation rows.")


if __name__ == "__main__":
    main()
