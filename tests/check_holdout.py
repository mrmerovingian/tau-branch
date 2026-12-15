"""Independent GLS and randomization checks for the two TESS sectors.

No analysis imports. Solve tridiagonal and nuisance normal equations
directly, evaluate the full periodic template, and enumerate sign masks.
"""
import csv
import gzip
from array import array
from collections import defaultdict
from datetime import datetime
from math import exp, expm1, fsum, isclose, log, log1p, sqrt
from pathlib import Path
from random import Random

DATA = Path(__file__).resolve().parents[1] / "data"
SOURCES = (0, 2, 3, 4, 6, 8)
N = 288
HALF = N//2
DAY = 86400


def check(x, ref):
    assert isclose(x, float(ref), rel_tol=2e-8, abs_tol=1.e-11), (x, ref)


def table(name):
    with (DATA / ("holdout" + name + ".csv")).open() as f:
        return list(csv.DictReader(f))


def frames():
    stars = defaultdict(dict)
    with gzip.open(DATA / "controls-flux.csv.gz", "rt") as f:
        for r in csv.DictReader(f):
            if r["q"] == "0" and int(r["idx"]) in SOURCES:
                stars[int(r["j"])][int(r["idx"])] = float(r["flux"])
    out = {46: [], 91: []}
    with (DATA / "tess.csv").open() as f:
        for j, r in enumerate(csv.DictReader(f)):
            if r["quality"] != "0":
                continue
            sector = int(r["sector"])
            assert set(stars[j]) == set(SOURCES) and stars[j][0] == float(r["flux"])
            stamp = datetime.strptime(r["image_id"][4:17], "%Y%j%H%M%S")
            times = dict(hjd=(float(r["hjd"])-2458000)*DAY,
                         bjd=(float(r["bjd"])-2458000)*DAY,
                         ffi=(stamp-datetime(2017, 9, 3, 12)).total_seconds()
                             + (300 if sector == 46 else 100))
            out[sector].append((times, stars[j]))
    return out


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def invert(m):
    n = len(m)
    aug = [r + [float(i == j) for j in range(n)] for i, r in enumerate(m)]
    for i in range(n):
        p = aug[i][i]
        assert p > 0
        aug[i] = [x/p for x in aug[i]]
        for j in range(n):
            if i != j:
                aug[j] = [x-aug[j][i]*y for x, y in zip(aug[j], aug[i])]
    return [r[n:] for r in aug]


class Fit:
    def __init__(self, key, data, ids, step, row):
        self.key = key
        self.ids = ids
        self.data = data
        self.clock = row["clock"]
        self.period = int(row["period"])
        self.step = step
        idx, tau = int(row["idx"]), int(row["tau"])
        self.pivot = []
        self.factor = []
        for j, i in enumerate(ids):
            f = 1/self.pivot[j-1] if j and i == ids[j-1]+1 else 0.
            self.pivot.append(2+(step/tau if tau else 0)-f)
            self.factor.append(f)

        def delta(k):
            return [log(data[i][1][k] / data[i-1][1][k]) for i in ids]

        self.y = delta(idx)
        x = [[1.]*len(ids)]
        if row["controls"] == "1":
            x.extend(delta(k) for k in SOURCES if k != idx)
        self.z = [self.solve(v) for v in x]
        self.inv = invert([[dot(v, w) for w in self.z] for v in x])

    def solve(self, x):
        y = list(x)
        for i in range(1, len(y)):
            y[i] += self.factor[i]*y[i-1]
        y[-1] /= self.pivot[-1]
        for i in range(len(y)-2, -1, -1):
            y[i] = (y[i]+(y[i+1] if self.factor[i+1] else 0))/self.pivot[i]
        return y

    def fit(self, i):
        # Reference formula at every frame. Unlike the edge search, no
        # integer rounding is used to identify frames near the switch.
        p = self.period
        center = ((i+.5)/N + .25)*p
        ts = self.data

        def frac(k):
            dist = abs((ts[k][0][self.clock]-center+p/2) % p - p/2)
            return min(1., max(0., .5 + (p/4-dist)/self.step))

        t = [(frac(k-1), frac(k)) for k in self.ids]
        edge = [(j, a, b) for j, (a, b) in enumerate(t) if b != a]
        x = [b-a for a, b in t]
        u = self.solve(x)
        rhs = [dot(x, z) for z in self.z]
        for r, z in zip(self.inv, self.z):
            c = dot(r, rhs)
            u = [a-c*b for a, b in zip(u, z)]
        return dot(u, self.y), dot(u, x), array("d", u), edge


def designs(data, row):
    results = []
    for sector, frames_ in data.items():
        width = 600 if sector == 46 else 200
        bins = defaultdict(list)
        for i, (a, b) in enumerate(zip(frames_, frames_[1:]), start=1):
            if abs((b[0]["hjd"]-a[0]["hjd"])/width-1) > .01:
                continue
            def block(t):
                return int((t[0]["hjd"]/3600-int(row["shift"]))//(24*int(row["days"])))
            if block(a) == block(b):
                bins[block(a)].append(i)
        fits = [Fit(key, frames_, ids, width, row) for key, ids in bins.items() if len(ids) >= 20]
        assert len(fits) == int(row[f"blocks{sector}"])
        assert sum(len(f.ids) for f in fits) == int(row[f"n{sector}"])
        results.append(fits)
    return results


def orbit(scores):
    vals = [0.]
    for v in scores:
        vals = [x+sign*v for x in vals for sign in (1, -1)]
    return vals


def upper(vals):
    # Explicit tie handling for exact zero blocks and the capped max-min.
    groups = defaultdict(list)
    for i, v in enumerate(vals):
        groups[v].append(i)
    n, result = 0, [0]*len(vals)
    for v in sorted(groups, reverse=True):
        n += len(groups[v])
        for i in groups[v]:
            result[i] = n
    return result


def one(data, row):
    train, test = designs(data, row)
    i = int(row["i"])
    for sector, fits in zip((46, 91), (train, test)):
        u = [f.fit(i) for f in fits]
        scores = [v[0] for v in u]
        check(fsum(scores)/fsum(v[1] for v in u), row[f"b{sector}"])
    tails = upper(orbit(scores))
    assert sum(v > 0 for v in scores) == int(row["positive"])
    assert tails[0] == int(row["exceed"]) and len(tails) == int(row["total"])
    check(tails[0]/len(tails), row["p"])
    return tails


def frequencies(data, rows):
    assert len(rows) == 29
    tails = {}
    for r in rows:
        p = one(data, r)
        if r["mode"] in ("period", "base"):
            tails[int(r["period"])] = p
    assert set(tails) == {DAY+s*d for d in (0, 35, 71, 300, 900, 1800, 3600) for s in (-1, 1)}
    smallest = list(map(min, zip(*tails.values())))
    scan = table("-frequency")
    assert len(scan) == len(tails)
    for r in scan:
        t = tails.pop(int(r["period"]))
        assert int(r["raw"]) == t[0]
        adj = sum(q <= t[0] for q in smallest)
        assert adj == int(r["adjusted"]) and int(r["total"]) == len(t)
        check(adj/len(t), r["p_fwer"])


def provenance(data, row):
    anchored = table("-clock")
    assert {r["clock"] for r in anchored} == {"hjd", "bjd", "ffi"}
    for r in anchored:
        key = r["clock"]
        times = sorted(t[key]-t["hjd"] for t, _ in data[46])
        shift = times[len(times)//2]
        check(shift, r["offset"])
        source = {s: [(dict(t, anchor=t[key]-shift), y) for t, y in values]
                  for s, values in data.items()}
        for sec, fits in zip((46, 91), designs(source, dict(row, clock="anchor"))):
            dif = [t["anchor"]-t["hjd"] for t, _ in source[sec]]
            check(min(dif), r[f"min{sec}"])
            check(max(dif), r[f"max{sec}"])
            results = [fit.fit(int(row["i"])) for fit in fits]
            check(fsum(x[0] for x in results)/fsum(x[1] for x in results), r[f"b{sec}"])
    with (DATA / "controls-phase.csv").open() as f:
        old = list(csv.DictReader(f))
    comparison = table("-past")
    assert len(comparison) == 8 and sum(float(x["b91"]) > 0 for x in comparison) == 3
    for r in comparison:
        variants = [x for x in old if x["group"] == "fixed"
                    and x["hour"] == r["hour"] and x["degree"] == r["degree"]]
        assert all(float(x["b46"]) <= float(r["b46"]) for x in variants)
        assert any(all(x[k] == v for k, v in r.items()) for x in variants)


def training(data, row):
    groups = designs(data, row)
    curves = []
    for group in groups:
        curves.append([[f.fit(i) for f in group] for i in range(HALF)])
    info = [[fsum(x[1] for x in phase) for phase in band]*2 for band in curves]
    score = [[fsum(x[0] for x in phase) for phase in band] for band in curves]
    selected = max(range(N), key=lambda i: (1 if i < HALF else -1)
                   * score[0][i % HALF]/sqrt(info[0][i]))
    assert selected == int(row["i"])
    by_block = table("-blocks")
    assert len(by_block) == sum(map(len, groups))
    for s, (group, band) in enumerate(zip(groups, curves)):
        for f, (v, d, _, _) in zip(group, band[selected % HALF]):
            r = by_block.pop(0)
            assert int(r["sector"]) == (46, 91)[s] and int(r["block"]) == f.key
            assert int(r["pairs"]) == len(f.ids)
            check(-v if selected >= HALF else v, r["score"])
            check(d, r["info"])
            if d > 0:
                check(float(r["score"])/d, r["b"])
            else:
                assert r["b"] == ""

    m = 2**len(groups[1])
    joint = [(-1., 0, 0)]*m
    phases = table("-phase")
    assert len(phases) == N
    for i, r in enumerate(phases):
        assert int(r["i"]) == i and int(r["total"]) == m
        s = 1 if i < HALF else -1
        first = s*score[0][i % HALF]/info[0][i]
        vals = orbit([s*x[0] for x in curves[1][i % HALF]])
        ranks = upper(vals)
        if i == selected:
            fixed = ranks
        assert int(r["exceed"]) == ranks[0]
        check(first, r["b46"])
        check(vals[0]/info[1][i], r["b91"])
        check(info[0][i], r["info46"])
        check(info[1][i], r["info91"])
        for j in range(m):
            v = min(first, vals[j]/info[1][i])
            if v > joint[j][0]:
                joint[j] = v, i, ranks[j]
    variants = dict(train=fixed, reuse=[x[2] for x in joint],
                    repeat_search=upper([x[0] for x in joint]))
    for r in table("-selection"):
        v = variants.pop(r["rule"])
        assert int(r["i"]) == (selected if r["rule"] == "train" else joint[0][1])
        assert v[0] == int(r["observed"]) and int(r["total"]) == m
        check(v[0]/m, r["p"])
        assert int(r["reject"]) == sum(x <= .05*m for x in v)
    assert not variants
    return groups, curves, info, selected


def injections(curves, info):
    def additions(phase, amplitude, band):
        for _, _, _, e in band[phase % HALF]:
            def inc(x):
                return log1p(amplitude*(x if phase < HALF else 1-x))
            yield [(j, inc(b)-inc(a)) for j, a, b in e]

    def scores(t, changes):
        return [val + sum(weight[j]*x for j, x in signal)
                for (val, _, weight, _), signal in zip(t, changes)]

    tests = table("-injections")
    assert len(tests) == 6
    for r in tests:
        amplitude = float(r["amplitude"])
        counts = [0]*4
        for i in range(N):
            train, test = curves
            extra = list(additions(i, amplitude, train))
            z = [fsum(scores(t, extra))/sqrt(info[0][j]) for j, t in enumerate(train)]
            k = max(range(HALF), key=lambda j: abs(z[j]))
            if z[k] < 0:
                k += HALF
            vals = scores(test[k % HALF], additions(i, amplitude, test))
            if k >= HALF:
                vals = [-v for v in vals]
            permutations = orbit(vals)
            positive = sum(v >= permutations[0] for v in permutations) <= .05*len(permutations)
            timed = min(abs(i-k), N-abs(i-k)) <= 2
            accurate = abs(expm1(fsum(vals)/info[1][k])-amplitude) <= .2*amplitude
            for j, ok in enumerate((positive, timed, accurate, positive and timed and accurate)):
                counts[j] += ok
        assert int(r["trials"]) == N
        assert counts == [int(r[k]) for k in ("reject", "timed", "accurate", "all3")]


def null_check(group, phase, selected):
    # Compute Gaussian covariances by factoring cross-block kernels at the
    # first and last exposure times. Within blocks sum all pairs explicitly.
    weights = []
    for f, (_, _, u, _) in zip(group, phase):
        coeff = defaultdict(float)
        for j, k in enumerate(f.ids):
            coeff[k] += u[j]
            coeff[k-1] -= u[j]
        items = [(f.data[j][0]["hjd"]/3600, c) for j, c in sorted(coeff.items()) if c]
        if items:
            weights.append(items)
    assert selected == 245 and len(weights) == 9
    m = len(weights)
    assert len(table("-null")) == 6
    for r in table("-null"):
        model, tau = r["kind"], float(r["hours"])
        smooth = int(model == "smooth")
        white = float(r["white"])
        cov = [[0.]*m for _ in weights]
        edges = []
        for i, v in enumerate(weights):
            independent = fsum(x*x for _, x in v)
            if model == "white":
                cov[i][i] = independent
                continue
            cov[i][i] = independent*(1+white**2)
            diag = 0.
            for j, (tj, cj) in enumerate(v):
                for tk, ck in v[:j]:
                    d = (tj-tk)/tau
                    diag += cj*ck*exp(-d)*(1+smooth*d)
            cov[i][i] += 2*diag
            l, h = v[0][0], v[-1][0]
            moments = []
            for edge in (l, h):
                q = [(abs(t-edge)/tau, x) for t, x in v]
                moments.append((fsum(exp(-d)*x for d, x in q),
                                fsum(d*exp(-d)*x for d, x in q)))
            (a, b), right = moments
            for j, (end, c, d) in enumerate(edges):
                t = (l-end)/tau
                cov[i][j] = exp(-t)*(a*c*(1+smooth*t) + smooth*(a*d+b*c))
            edges.append((h, *right))
        corr = max(abs(cov[i][j])/sqrt(cov[i][i]*cov[j][j]) for i in range(m) for j in range(i))
        assert abs(corr-float(r["maxcorr"])) < 1.e-7
        # LDL^T using the nonzero blocks. Draw the unused entry as well.
        lower, scale = [], []
        for i in range(m):
            u = []
            for j in range(i):
                val = cov[i][j] - fsum(scale[k]*u[k]*lower[j][k] for k in range(j))
                u.append(val/scale[j])
            scale.append(cov[i][i]-fsum(scale[j]*u[j]**2 for j in range(i)))
            lower.append(u+[1.])
        rng = Random(32004691)
        rejected = 0
        assert int(r["trials"]) == 4096
        for _ in range(4096):
            z = [rng.gauss(0, 1) for _ in group]
            z = [x for x, entry in zip(z, phase) if entry[1] > 0]
            scores = [dot(v, [x*sqrt(y) for x, y in zip(z, scale)]) for v in lower]
            cases = orbit(scores)
            rejected += sum(v >= cases[0] for v in cases) <= .05*len(cases)
        assert rejected == int(r["reject"]), (r, rejected)
        check(rejected/4096, r["rate"])


def main():
    data, rows = frames(), table("")
    frequencies(data, rows)
    provenance(data, rows[0])
    groups, curves, info, selected = training(data, rows[0])
    null_check(groups[1], curves[1][selected % HALF], selected)
    injections(curves, info)
    print("Independent holdout checks OK: 29 settings, 288 phases, 1024 sign masks,"
          " 24576 null simulations, 1728 injections.")


if __name__ == "__main__":
    main()
