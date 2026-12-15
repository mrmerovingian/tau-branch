"""One-way, retrospective TESS phase transfer with simultaneous controls.

Run with python3 -B analysis/holdout.py. Standard library only. All phases
use the times of the target (shared images), not those of individual stars.
"""
import csv
import gzip
from collections import Counter, defaultdict
from datetime import datetime
from math import ceil, exp, expm1, floor, fsum, log, log1p, sqrt
from pathlib import Path
from random import Random
from statistics import median

DATA = Path(__file__).resolve().parents[1] / "data"
STARS = (0, 2, 3, 4, 6, 8)
STEP = {46: 600, 91: 200}
DAY = 86400
M = 288
HALF = M // 2
SEED = 32004691
N_SIM = 4096


def write(name, rows):
    with (DATA / f"holdout{name}.csv").open("w", newline="", encoding="utf-8") as f:
        out = csv.DictWriter(f, list(rows[0]), lineterminator="\n")
        out.writeheader()
        out.writerows(rows)


def observations():
    values = defaultdict(dict)
    with gzip.open(DATA / "controls-flux.csv.gz", "rt") as f:
        for row in csv.DictReader(f):
            idx = int(row["idx"])
            if idx in STARS and int(row["q"]) == 0:
                values[int(row["j"])][idx] = log(float(row["flux"]))
    by_sector = defaultdict(list)
    with (DATA / "tess.csv").open() as f:
        for j, row in enumerate(csv.DictReader(f)):
            if int(row["quality"]):
                continue
            assert set(values[j]) == set(STARS) and values[j][0] == log(float(row["flux"]))
            sec = int(row["sector"])
            stamp = datetime.strptime(row["image_id"][4:17], "%Y%j%H%M%S")
            # Elapsed civil seconds on the filename grid, a diagnostic clock.
            ffi = (stamp - datetime(2017, 9, 3, 12)).total_seconds() + STEP[sec]/2
            times = {key: (float(row[key])-2458000)*DAY for key in ("hjd", "bjd")}
            by_sector[sec].append((dict(times, ffi=ffi), values[j]))
    assert tuple(map(lambda s: len(by_sector[s]), STEP)) == (2589, 5648)
    return by_sector


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def edges(pairs, clock, period, width):
    """Sparse exposure-fraction differences for all rising/falling edges."""
    out = [[] for _ in range(M)]
    for j, (left, right) in enumerate(pairs):
        a, b = left[0][clock], right[0][clock]
        assert 0 < b-a < width*1.01 < period/4
        lo = ceil((a-width/2)*M/period - 0.5)
        hi = floor((b+width/2)*M/period - 0.5)
        for k in range(lo, hi+1):
            edge = (k+0.5)*period/M
            x = min(1., max(0., 0.5+(a-edge)/width))
            y = min(1., max(0., 0.5+(b-edge)/width))
            if y != x:
                out[k % M].append((j, x, y))
                out[(k+HALF) % M].append((j, 1-x, 1-y))
    return out


class Block:
    """Separate nuisance fit within each block. No whitening across gaps."""

    def __init__(self, key, pairs, step, tau, clock, period, idx, controls):
        self.key = key
        self.pairs = pairs
        self.edges = edges(pairs, clock, period, step)
        # D D^T + (step/tau) I = L L^T, with bidiagonal L.
        self.diag, self.link = [], []
        for j, (left, _) in enumerate(pairs):
            shared = j and pairs[j-1][1] is left
            a = 1/self.diag[-1] if shared else 0.
            self.diag.append(sqrt(2 + (step/tau if tau else 0) - a*a))
            self.link.append(a)

        def delta(k):
            return [b[1][k]-a[1][k] for a, b in pairs]

        self.basis = []
        cols = [[1.]*len(pairs)]  # arbitrary linear trend per block
        if controls:
            cols += [delta(k) for k in STARS if k != idx]
        for col in cols:
            v = self.whiten(col)
            for _ in range(2):
                v = self.residual(v)
            norm = sqrt(dot(v, v))
            assert norm > 1.e-10
            self.basis.append([x/norm for x in v])
        self.weights = self.adjoint(self.residual(self.whiten(delta(idx))))
        self.scores, self.info = [], []
        for edge in self.edges[:HALF]:
            x = [0.]*len(pairs)
            for j, a, b in edge:
                x[j] = b-a
            z = self.whiten(x)
            self.info.append(max(0., dot(z, z)-sum(dot(z, q)**2 for q in self.basis)))
            self.scores.append(sum((b-a)*self.weights[j] for j, a, b in edge))
        self.info *= 2
        self.scores.extend([-v for v in self.scores])

    def whiten(self, x):
        out = []
        y = 0.
        for a, d, v in zip(self.link, self.diag, x):
            y = (v+a*y)/d
            out.append(y)
        return out

    def residual(self, v):
        for q in self.basis:
            c = dot(q, v)
            v = [x-c*y for x, y in zip(v, q)]
        return v

    def adjoint(self, v):
        out = [0.]*len(v)
        y = 0.
        for j in reversed(range(len(v))):
            out[j] = (v[j]+y)/self.diag[j]
            y = self.link[j]*out[j]
        return out

    def influence(self, phase):
        x = [0.]*len(self.pairs)
        for j, a, b in self.edges[phase]:
            x[j] = b-a
        return self.adjoint(self.residual(self.whiten(x)))

    def frame_weights(self, phase):
        weights = defaultdict(float)
        for (a, b), v in zip(self.pairs, self.influence(phase)):
            weights[a[0]["hjd"]] -= v
            weights[b[0]["hjd"]] += v
        return sorted(weights.items())


def blocks(series, sec, idx=0, clock="hjd", period=DAY, days=2, shift=0,
           tau=3600, controls=1):
    grouped = defaultdict(list)
    for a, b in zip(series, series[1:]):
        # The filename time is rounded to seconds (one 199 s pair in S91).
        if abs(b[0]["ffi"] - a[0]["ffi"] - STEP[sec]) > 1:
            continue
        k = floor((a[0]["hjd"] - shift*3600) / (days*DAY))
        if (b[0]["hjd"]-shift*3600) < (k+1)*days*DAY:
            grouped[k].append((a, b))
    return [Block(k, pairs, STEP[sec], tau, clock, period, idx, controls)
            for k, pairs in grouped.items() if len(pairs) >= 20]


def base_fit(sec, series=None):
    """Return HJD seconds and a reusable GLS coefficient for any template.

    t, fit = base_fit(46)
    b = fit([fraction(x) for x in t])
    Input templates must use all quality-zero frames, in the returned order.
    """
    if series is None:
        series = observations()[sec]
    times = [row[0]["hjd"] for row in series]
    ids = {id(row): j for j, row in enumerate(series)}
    prepared = [(block, [ids[id(b)] for _, b in block.pairs])
                for block in blocks(series, sec)]

    def fit(values):
        if len(values) != len(times):
            raise ValueError("template length differs from frame count")
        score = info = 0.
        for block, right in prepared:
            diff = [values[j]-values[j-1] for j in right]
            z = block.whiten(diff)
            score += dot(diff, block.weights)
            info += max(0., dot(z, z)-sum(dot(z, q)**2 for q in block.basis))
        if info <= 0:
            raise ValueError("template has no residual variation")
        return score/info

    return times, fit


def anchored_clocks(obs, phase):
    """Hold the training HJD phase fixed instead of fitting a shifted grid."""
    fits = {s: base_fit(s, obs[s])[1] for s in STEP}
    rows = []
    for key in ("hjd", "bjd", "ffi"):
        shift = median(t[key]-t["hjd"] for t, _ in obs[46])
        row = dict(clock=key, offset=shift)
        for sec, width in STEP.items():
            times = [t[key]-shift for t, _ in obs[sec]]
            drift = [x-t["hjd"] for x, (t, _) in zip(times, obs[sec])]
            row[f"min{sec}"], row[f"max{sec}"] = min(drift), max(drift)
            peak = (phase+.5)*DAY/M + DAY/4
            fractions = [min(1., max(0., .5+(DAY/4-abs((x-peak+DAY/2)%DAY-DAY/2))/width))
                         for x in times]
            row[f"b{sec}"] = fits[sec](fractions)
        rows.append(row)
    write("-clock", rows)


def earlier_phases():
    """Retrospective signed check of the fixed comparison group in 0.31."""
    with (DATA / "controls-phase.csv").open() as f:
        source = list(csv.DictReader(f))
    rows = []
    for hour in (0, 6, 12, 18):
        for degree in (0, 1):
            subset = [r for r in source if r["group"] == "fixed"
                      and int(r["hour"]) == hour and int(r["degree"]) == degree]
            assert len(subset) == M
            best = max(subset, key=lambda r: float(r["b46"]))
            rows.append({k: best[k] for k in ("hour", "degree", "i", "b46", "b91")})
    write("-past", rows)


def count(scores):
    # A flip beats or ties the observed sum iff flipped scores sum to <=0.
    # Exact subset sums of the represented floats, including zero scores.
    values = [v.as_integer_ratio() for v in scores]
    denom = max(d for _, d in values)
    sums = [0]
    for x, d in values:
        h = x*(denom//d)
        sums += [v+h for v in sums]
    return sum(x <= 0 for x in sums)


def sector_stats(group):
    info = list(map(fsum, zip(*(b.info for b in group))))
    score = list(map(fsum, zip(*(b.scores for b in group))))
    assert min(info) > 0
    return score, info


def selected(score, info):
    return max(range(M), key=lambda i: score[i]/sqrt(info[i]))


def transfer(obs, mode, **params):
    args = dict(idx=0, clock="hjd", period=DAY, days=2, shift=0, tau=3600, controls=1)
    args.update(params)
    train, test = (blocks(obs[s], s, **args) for s in STEP)
    x, a = sector_stats(train)
    y, b = sector_stats(test)
    i = selected(x, a)
    scores = [v.scores[i] for v in test]
    total = 2**len(scores)
    n = count(scores)
    row = dict(mode=mode, **args, n46=sum(len(v.pairs) for v in train),
               n91=sum(len(v.pairs) for v in test), blocks46=len(train), blocks91=len(test),
               i=i, b46=x[i]/a[i], b91=y[i]/b[i], positive=sum(v > 0 for v in scores),
               exceed=n, total=total, p=n/total)
    return row, train, test


def comparisons(obs):
    result, train, test = transfer(obs, "base")
    rows = [result]
    for i in STARS[1:]:
        rows.append(transfer(obs, "star", idx=i)[0])
    for clock in ("bjd", "ffi"):
        rows.append(transfer(obs, "clock", clock=clock)[0])
    for hours in (6, 12, 18):
        rows.append(transfer(obs, "shift", shift=hours)[0])
    for width in (3, 4):
        rows.append(transfer(obs, "length", days=width)[0])
    for tau in (600, 21600, 0):
        rows.append(transfer(obs, "noise", tau=tau)[0])
    rows.append(transfer(obs, "raw", controls=0)[0])
    period_runs = [(result, test)]
    for diff in (35, 71, 300, 900, 1800, 3600):
        for sign in (-1, 1):
            row, _, group = transfer(obs, "period", period=DAY+sign*diff)
            rows.append(row)
            period_runs.append((row, group))
    frequency_scan(period_runs)
    return rows, train, test

def signs(scores):
    totals = [0.]
    for h in scores:
        totals = [v+h for v in totals] + [v-h for v in totals]
    return totals


def frequency_scan(runs):
    # Re-use the same sign mask for all periods. Only the training sector
    # chooses the phase, separately for each period.
    keys = [b.key for b in runs[0][1]]
    m = 2**len(keys)
    smallest = [m]*m
    for row, group in runs:
        assert keys == [b.key for b in group]
        values = signs([b.scores[row["i"]] for b in group])
        tails = {x: j for j, x in enumerate(sorted(values, reverse=True), start=1)}
        assert tails[values[0]] == row["exceed"]
        smallest = [min(old, tails[x]) for old, x in zip(smallest, values)]
    rows = []
    for row, _ in runs:
        raw = row["exceed"]
        corrected = sum(x <= raw for x in smallest)
        rows.append(dict(period=row["period"], raw=raw, adjusted=corrected,
                         total=m, p_fwer=corrected/m))
    write("-frequency", rows)


def diagnostics(train, test):
    """Compare phase selection rules on exactly the same block sign orbit."""
    x, a = sector_stats(train)
    y, b = sector_stats(test)
    k = selected(x, a)
    block_rows = []
    for sec, group in zip(STEP, (train, test)):
        for block in group:
            score, info = block.scores[k], block.info[k]
            block_rows.append(dict(sector=sec, block=block.key, pairs=len(block.pairs),
                                   score=score, info=info, b=score/info if info else ""))
    write("-blocks", block_rows)
    m = 2**len(test)
    phase_rows = []
    levels = [float("-inf")]*m
    counts = [m]*m
    phases = [0]*m
    for i in range(M):
        values = signs([block.scores[i] for block in test])
        assert abs(values[0]-y[i]) < 1.e-12
        # All tails at this i, preserving ties exactly.
        ranks = {v: j for j, v in enumerate(sorted(values, reverse=True), start=1)}
        tails = [ranks[v] for v in values]
        if i == k:
            fixed = tails
        for j, v in enumerate(values):
            level = min(x[i]/a[i], v/b[i])
            if level > levels[j]:
                levels[j], counts[j], phases[j] = level, tails[j], i
        phase_rows.append(dict(i=i, b46=x[i]/a[i], b91=y[i]/b[i],
                               info46=a[i], info91=b[i], exceed=tails[0], total=m))
    write("-phase", phase_rows)
    exact_joint = {v: j for j, v in enumerate(sorted(levels, reverse=True), start=1)}
    write("-selection", [
        dict(rule=rule, i=i, observed=tail[0], total=m, p=tail[0]/m,
             reject=sum(20*n <= m for n in tail))
        for rule, i, tail in (("train", k, fixed), ("reuse", phases[0], counts),
                              ("repeat_search", phases[0], [exact_joint[v] for v in levels]))
    ])
    return k


def covariance(weights, kind, hours, white):
    """Block score covariance from frame weights in O(nframes * nblocks).

    Include all inter-block correlations. A running pair of sums gives
    exp(-delta/tau) and (delta/tau) exp(-delta/tau) on the earlier frames.
    """
    n = len(weights)
    out = [[0.]*n for _ in weights]
    for src in range(n):
        old, a, b = None, 0., 0.
        for dest in range(src, n):
            for t, w in weights[dest]:
                d = (t-old)/(3600*hours) if old is not None else 0.
                f = exp(-d)
                a, b = f*a, f*(b+d*a)
                prev = a + (b if kind == "smooth" else 0.)
                if src == dest:
                    out[src][src] += w*w*(white**2+(kind != "white"))
                    if kind != "white":
                        out[src][src] += 2*w*prev
                        a += w
                else:
                    out[src][dest] += w*prev
                old = t
            out[dest][src] = out[src][dest]
    return out


def cholesky(cov):
    lower = []
    for i, row in enumerate(cov):
        v = []
        for j in range(i):
            if lower[j][j] == 0:  # no transition observed in this block
                assert row[j] == 0
                v.append(0.)
            else:
                v.append((row[j] - dot(v, lower[j]))/lower[j][j])
        v.append(sqrt(row[i]-dot(v, v)))
        lower.append(v)
    return lower


def null_tests(test, phase):
    weights = [block.frame_weights(phase) for block in test]
    m = 2**len(test)
    rows = []
    for kind, hours, white in (("white", 1, 1), ("ou", 1, 1), ("ou", 24, 0.5),
                               ("ou", 96, 0), ("smooth", 24, 0), ("smooth", 96, 0)):
        cov = covariance(weights, kind, hours, white)
        lower = cholesky(cov)
        corr = max(abs(cov[i][j])/sqrt(cov[i][i]*cov[j][j])
                   for j in range(len(test)) for i in range(j) if cov[i][i]*cov[j][j] > 0)
        rng = Random(SEED)  # common draws across models
        rejects = 0
        for _ in range(N_SIM):
            z = [rng.gauss(0, 1) for _ in test]
            exceed = count([dot(row, z) for row in lower])
            rejects += (20*exceed <= m)
        rows.append(dict(kind=kind, hours=hours if kind != "white" else 0, white=white,
                         maxcorr=corr, trials=N_SIM, reject=rejects, rate=rejects/N_SIM))
    write("-null", rows)


def inject(group, amplitude):
    # Add the exact log(1 + amplitude*T) contribution to each frame.
    # T is constant outside the sparse edges, so only those pairs enter.
    out = [[0.]*M for _ in range(HALF)]
    for block in group:
        extra = [[(j, log1p(amplitude*b)-log1p(amplitude*a)) for j, a, b in edge]
                 for edge in block.edges]
        for i in range(HALF):
            coeff = block.influence(i)
            for t, edge in enumerate(extra):
                out[i][t] += sum(coeff[j]*v for j, v in edge)
    return out


def recover(train, test):
    base, info = sector_stats(train)
    _, test_info = sector_stats(test)
    out = []
    for amplitude in (0.0005, 0.001, 0.002, 0.003, 0.005, 0.010):
        extra = inject(train, amplitude)
        key_count = Counter()
        for t in range(M):
            values = [base[j]+extra[j][t] for j in range(HALF)]
            values.extend([-v for v in values])
            k = selected(values, info)
            scores = []
            for block in test:
                coeff = block.influence(k)
                scores.append(block.scores[k] + sum(
                    coeff[j]*(log1p(amplitude*b)-log1p(amplitude*a))
                    for j, a, b in block.edges[t]))
            ok = 20*count(scores) <= 2**len(test)
            close = min((t-k) % M, (k-t) % M) <= 2
            est = expm1(fsum(scores)/test_info[k])
            accurate = abs(est/amplitude-1) <= 0.20
            key_count.update(dict(reject=int(ok), timed=int(close),
                                  accurate=int(accurate), all3=int(ok and close and accurate)))
        out.append(dict(amplitude=amplitude, trials=M, **key_count))
    write("-injections", out)


def main():
    obs = observations()
    earlier_phases()
    rows, train, test = comparisons(obs)
    write("", rows)
    k = diagnostics(train, test)
    anchored_clocks(obs, k)
    null_tests(test, k)
    recover(train, test)
    print("HJD:", rows[0])


if __name__ == "__main__":
    main()
