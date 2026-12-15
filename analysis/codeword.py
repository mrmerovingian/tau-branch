"""Manchester / binary simplex decoder on actual TESS exposures of 3C 273.

Run python3 -B analysis/codeword.py.  Standard library only.
"""
import csv
from collections import defaultdict
from math import exp, expm1, fsum, log, log1p, sqrt
from pathlib import Path
from random import Random

if __package__:
    from . import forecast as fc
    from . import holdout as ho
else:
    import forecast as fc
    import holdout as ho


OUT = Path(__file__).resolve().parents[1] / "data"
DAY, ZERO, HALF = 86400, 1565*86400+73650, 2880
MASKS = (1, 2, 4, 8, 3, 5, 6, 7, 9, 10, 11, 12, 13, 14, 15)
WORDS = [tuple((-1)**(bin(m & k).count("1")) for k in MASKS) for m in range(16)]
SECTORS = (46, 91)
PARTS = {"data": range(4), "check": range(4, 15)}
LEVELS = (0., .0005, .001, .0015, .002, .003, .004, .005,
          .0075, .01, .015, .02, .03, .05)
MC, SEED = 2048, 340273
UNIT = 10**12  # only for exact sign ranks, in log flux
LOOKS = len(WORDS)*len(ho.STARS)


def write(suffix, rows):
    with (OUT / f"codeword{suffix}.csv").open("w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def cluster(data, sector):
    """One signed step coefficient per slot, day and 2-day block."""
    half = ho.STEP[sector]/2
    chips = defaultdict(list)
    for j, (clock, _) in enumerate(data):
        t = clock["hjd"] - ZERO
        k = int(t//HALF)
        if k*HALF+half <= t <= (k+1)*HALF-half:
            chips[k].append((j, t-(k//2*2+1)*HALF))
    slots = defaultdict(lambda: defaultdict(list))
    for k in sorted(chips):
        if k % 2 or len(chips[k]) < 2 or len(chips.get(k+1, [])) < 2:
            continue
        x = chips[k]+chips[k+1]
        t0 = fsum(t for _, t in x)/len(x)
        cut = len(chips[k])/len(x)
        slope = fsum(t-t0 for _, t in chips[k])/fsum((t-t0)**2 for _, t in x)
        z = [(j, int(t < 0)-cut-slope*(t-t0)) for j, t in x]
        info = fsum(v*v for _, v in z)
        w = [(j, v/info) for j, v in z]
        assert info > 0 and abs(fsum(v for _, v in w)) < 1e-12
        slots[k//60][k//2 % 15].append(w)
    return {b: [[(j, v/len(grid[i])) for day in grid[i] for j, v in day]
                for i in range(15)] for b, grid in sorted(slots.items()) if len(grid) == 15}


def residuals(data, index):
    return [row[index] - fsum(row[k] for k in ho.STARS if k != index)/5 for _, row in data]


def contrasts(groups, target):
    return [[fsum(target[j]*v for j, v in cell) for cell in rows] for rows in groups.values()]


def covariance(data, groups, kind, hours):
    """W K W^T on the complete set of slot estimates, including all gaps."""
    weights = [cell for grid in groups.values() for cell in grid]
    n = len(weights)
    if kind == "white":
        return [[fsum(v*v for _, v in cell) if i == j else 0.
                 for j, cell in enumerate(weights)] for i in range(n)]
    sequence = sorted((data[j][0]["hjd"], i, w) for i, cell in enumerate(weights)
                      for j, w in cell)
    assert len(sequence) == len(set(t for t, _, _ in sequence))
    lags = [(t-prev)/(3600*hours) for (t, _, _), (prev, _, _) in zip(sequence[1:], sequence)]
    events = list(zip(sequence, [0.]+lags, [1.]+[exp(-u) for u in lags]))
    previous = [[0.]*n for _ in range(n)]
    for target in range(n):
        a, b = 0., 0.
        row = previous[target]
        for (_, i, w), delay, decay in events:
            a, b = decay*a, decay*(b+delay*a)
            row[i] += w*(a+b if kind == "smooth" else a)
            if target == i:
                row[i] += w*w/2
                a += w
    return [[previous[i][j]+previous[j][i] for j in range(n)] for i in range(n)]


def contraction(matrix, indices, signs, d):
    """One scalar protocol per part and word, per block."""
    rows = [[(j*15+k, signs[k]/len(indices)) for k in indices] for j in range(d)]
    return [[fsum(a*b*matrix[i][j] for i, a in p for j, b in q) for q in rows] for p in rows]


def guard(data, groups, sector):
    d = len(groups)
    kernels = {(k, h): covariance(data, groups, k, h) for k, h in fc.KERNELS}
    records = []
    for m, signs in enumerate(WORDS):
        for part, indices in PARTS.items():
            scales = {}
            for key, matrix in kernels.items():
                cov = contraction(matrix, indices, signs, d)
                det = 2*fsum(log(row[-1]) for row in ho.cholesky(cov))
                v = fsum(map(fsum, cov))/d
                scales[key] = exp((det-d*log(v))/(2*(d-1)))
            kind, hours = min(scales, key=scales.get)
            g = scales[kind, hours]
            records.append(dict(sector=sector, word=m, part=part, blocks=d, g=g,
                                kind=kind, hours=hours, critical=fc.critical(d-1, LOOKS)/g))
    return kernels, records


def tally(values, m):
    word = WORDS[m]
    scores = {}
    for sec, x in values.items():
        d = len(x)
        for part, indices in PARTS.items():
            u = [fsum(row[k]*word[k] for k in indices)/len(indices) for row in x]
            b = fsum(u)/d
            se = sqrt(fsum((v-b)**2 for v in u)/(d*(d-1)))
            scores[sec, part] = (b, se)
    return scores


def estimates(values):
    return {s: [fsum(col)/len(grid) for col in zip(*grid)] for s, grid in values.items()}


def margins(y, signs):
    return [v*c for v, c in zip(y, signs)]


def orbit(values):
    """All joint sign assignments. Integer margins avoid floating tie breaks."""
    out = {}
    for s, grid in values.items():
        masks = [([0]*15, 0)]
        for row in grid:
            w = [round(v*UNIT) for v in row]
            masks = [([u+e*v for u, v in zip(z, w)], n+e) for z, n in masks for e in (1,-1)]
        out[s] = masks
    return out


def names(x):
    return sum(1 << i for i in range(4) if x[i] < 0)


def decode(orb, m, shift=0):
    """Exact rank over both complete sign orbits and all 16 candidate words.

    For each sector and sign mask the four data signs specify at most one
    codeword with positive margin. Count the surviving parity coincidences
    at the observed threshold. No division before comparing integers.
    """
    code = WORDS[m]
    d = {s: len(vals).bit_length()-1 for s, vals in orb.items()}
    size = d[46]*d[91]
    bounds = []
    for s in SECTORS:
        signals, n = orb[s][0]
        assert n == d[s]
        bounds.append(min(v*c+shift*n for v, c in zip(signals, code))*(size//n))
    margin = min(bounds)
    total = len(orb[46])*len(orb[91])
    if margin <= 0:
        return False, total, total
    hits = {}
    for sec, rows in orb.items():
        minimum = (margin*d[sec]+size-1)//size
        counts = [0]*16
        for y, n in rows:
            delta = shift*n
            # A threshold on magnitude is necessary even on the first bit.
            if abs(y[0]+delta*code[0]) < minimum:
                continue
            label = 0
            for j in range(4):
                v = y[j]+delta*code[j]
                if abs(v) < minimum:
                    break
                label += (v < 0) << j
            else:
                predicted = WORDS[label]
                for j in range(4, 15):
                    if predicted[j]*(y[j]+delta*code[j]) < minimum:
                        break
                else:
                    counts[label] += 1
        hits[sec] = counts
    count = sum(a*b for a, b in zip(hits[46], hits[91]))
    assert 0 < count <= total
    return True, count, total


def catalogue(values, index, thresholds):
    cells, words, scores = [], [], []
    by_sector = estimates(values)
    for s, bits in by_sector.items():
        for j, (k, val) in enumerate(zip(MASKS, bits)):
            cells.append(dict(idx=index, sector=s, bit=j+1, mask=k, estimate=val))
    orb = orbit(values)
    for m, signs in enumerate(WORDS):
        parts = tally(values, m)
        metrics = []
        for key, (b, se) in parts.items():
            s, part = key
            critical = thresholds[s, m, part]
            metrics.append(b/(se*critical))
            scores.append(dict(idx=index, sector=s, word=m, part=part,
                               b=b, se=se, t=b/se, critical=critical))
        raw = {s: margins(bits, signs) for s, bits in by_sector.items()}
        errors = {s: sum(v <= 0 for v in vals) for s, vals in raw.items()}
        margin = min(map(min, raw.values()))
        decoded, count, total = decode(orb, m)
        assert decoded == (margin > 0)
        words.append(dict(idx=index, word=m, bits="".join(str(int(x < 0)) for x in signs),
                          errors46=errors[46], errors91=errors[91], margin=margin,
                          ratio=min(metrics), decoded=int(decoded), hits=count, total=total,
                          accepted=int(min(metrics) > 1 and count*20*len(ho.STARS) <= total)))
    return words, cells, scores


def upper_limits(scores, guards):
    """Invert the four lower-tail tests for the actual word, then union
    over the 16 possibilities. Only 3C 273 is the target for the bound.
    """
    obs = {(r["word"], r["sector"], r["part"]): (r["b"], r["se"])
           for r in scores if r["idx"] == 0}
    out = []
    for rho in (0, 1, 3):
        for m in range(len(WORDS)):
            cuts = []
            for g in guards:
                if g["word"] != m:
                    continue
                sector, part = g["sector"], g["part"]
                b, se = obs[m, sector, part]
                h = fc.critical(g["blocks"]-1, 4)*sqrt(1+rho)/g["g"]
                cuts.append((b+h*se, sector, part))
            assert len(cuts) == 4
            beta, sector, part = min(cuts)
            out.append(dict(word=m, rho=rho, sector=sector, part=part,
                            beta=beta, upper=expm1(max(0., beta))))
    return out


def previous_selection(values, guards):
    """Limits robust to using sector 46 in the previous choice of phase.

    The two conditional tests need only sector 91. The scan bound uses
    the union inequality over the original 288 possible grid origins.
    """
    out = []
    for m, word in enumerate(WORDS):
        parts = tally(values, m)
        bounds = defaultdict(list)
        for g in guards:
            if g["word"] != m:
                continue
            s, part, df = g["sector"], g["part"], g["blocks"]-1
            b, se = parts[s, part]
            bounds["scan288"].append(b+fc.critical(df, 4*288)*se/g["g"])
            if s != 91:
                continue
            bounds["gauss91"].append(b+fc.critical(df, 2)*se/g["g"])
            ids = PARTS[part]
            subset = [(0., 0)]
            for block in values[91]:
                score = fsum(block[k]*word[k] for k in ids)/len(ids)
                subset += [(y+score, n+1) for y, n in subset]
            rank = len(subset)//40
            assert rank == 6
            means = sorted((y/n for y, n in subset if n), reverse=True)
            bounds["sign91"].append(means[rank-1])
        for mode, cuts in bounds.items():
            value = min(cuts)
            out.append(dict(mode=mode, word=m, beta=value, upper=expm1(max(0., value))))
    return out


def simulation_model(values, models, key):
    """Match the summed slot variance after removing each repeated mean."""
    scale, factors = {}, {}
    y = estimates(values)
    for s, data in values.items():
        cov = models[s][key]
        d = len(data)
        residual = fsum((v-y[s][i])**2 for row in data for i, v in enumerate(row))
        trace = fsum(row[i] for i, row in enumerate(cov))
        along = fsum(cov[15*j+i][15*k+i] for i in range(15) for j in range(d) for k in range(d))/d
        scale[s] = sqrt(residual/(trace-along))
        factors[s] = ho.cholesky(cov)
    return scale, factors


def simulate(scale, factors):
    rng = Random(SEED)
    for k in range(MC):
        values = {}
        for s, L in factors.items():
            normal = [rng.gauss(0, scale[s]) for _ in L]
            x = [ho.dot(row, normal) for row in L]
            values[s] = [x[i:i+15] for i in range(0, len(x), 15)]
        yield values, k % len(WORDS)


def recovery(real, models, thresholds):
    results, details = [], []
    for label, key in [("observed", None), ("white", ("white", 0)), ("ou24", ("ou", 24))]:
        if key is None:
            scale = {s: "" for s in SECTORS}
            draws = [(real, j) for j in range(len(WORDS))]
        else:
            scale, factors = simulation_model(real, models, key)
            draws = simulate(scale, factors)
        counts = {a: [0]*4 for a in LEVELS}
        for trial, (values, sent) in enumerate(draws):
            orb = orbit(values)
            for a, accum in counts.items():
                # No signal: count any decoded word. The observed zero-dose
                # case is the single actual time series, not 16 replications.
                if a == 0 and key is None and trial:
                    continue
                m = sent if a else names(orb[46][0][0])
                accum[0] += 1
                beta = log1p(a)
                decoded, hits, total = decode(orb, m, round(beta*UNIT))
                exact = decoded and hits*20*len(ho.STARS) <= total
                accepted = False
                if decoded:
                    accum[1] += 1
                    if exact:
                        accum[2] += 1
                        accepted = all(b+beta > thresholds[s, m, p]*se
                                       for (s, p), (b, se) in tally(values, m).items())
                        accum[3] += accepted
                if key is None:
                    details.append(dict(alpha=a, word=m if a else -1, decoded=int(decoded),
                                        hits=hits, total=total, exact=int(exact),
                                        accepted=int(accepted)))
        for a, (n, decoded, exact, accepted) in counts.items():
            results.append(dict(model=label, alpha=a, trials=n, decoded=decoded, exact=exact,
                                accepted=accepted, scale46=scale[46], scale91=scale[91]))
    return results, details


def main():
    data = ho.observations()
    groups = {s: cluster(data[s], s) for s in SECTORS}
    models, guards, summary = {}, [], []
    for s in SECTORS:
        models[s], bounds = guard(data[s], groups[s], s)
        guards.extend(bounds)
        for k, grid in groups[s].items():
            # Deterministic bound for an arbitrary C² log-flux baseline.
            def moment(j, v):
                t = data[s][j][0]["hjd"]-ZERO
                rel = t % (2*HALF)-HALF
                return abs(v)*(rel/DAY)**2/2
            for i, cell in enumerate(grid):
                moment2 = fsum(moment(j, v) for j, v in cell)
                summary.append(dict(sector=s, block=k, bit=i+1, frames=len(cell), moment2=moment2))
    thresholds = {(row["sector"], row["word"], row["part"]): row["critical"] for row in guards}
    words, cells, scores = [], [], []
    for idx in ho.STARS:
        vals = {s: contrasts(groups[s], residuals(data[s], idx)) for s in SECTORS}
        if idx == 0:
            real = vals
        w, b, p = catalogue(vals, idx, thresholds)
        words.extend(w)
        cells.extend(b)
        scores.extend(p)
    write("", words)
    write("-bits", cells)
    write("-scores", scores)
    write("-thresholds", guards)
    write("-layout", summary)
    write("-limit", upper_limits(scores, guards))
    write("-selection", previous_selection(real, guards))
    print("Best agreement per source, minimum Hamming errors / 30:",
          {i: min(r["errors46"]+r["errors91"] for r in words if r["idx"] == i)
           for i in ho.STARS}, flush=True)
    power, details = recovery(real, models, thresholds)
    write("-power", power)
    write("-injections", details)
    print("Final recovery counts:", [r["accepted"] for r in power])


if __name__ == "__main__":
    main()
