"""Independent continuous phase guard on all cells, including their endpoints.

Exact support arithmetic, within-half slope estimates, exponential moment
composition and independent beta-series Student tails. No analysis imports.
"""
import csv
from argparse import ArgumentParser
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction
from functools import lru_cache
from math import exp, expm1, fsum, log

if __package__:
    from . import check_codephase as cp
else:
    import check_codephase as cp


CW = cp.cw
DAY = 86400
SCALE = 10**12
CHIP = 2880*SCALE


@lru_cache(None)
def observations():
    times = defaultdict(list)
    with (CW.DATA/"tess.csv").open() as f:
        for row in csv.DictReader(f):
            if int(row["quality"]):
                continue
            t = (Fraction(row["hjd"])-2459565)*DAY
            assert abs(t-611*DAY)+360 < 624*DAY
            assert (t*SCALE).denominator == 1
            times[int(row["sector"])].append(int(t*SCALE))
    assert Fraction(624*DAY*96, DAY*1000-96) < 60
    data = cp.observed()
    assert all(len(times[s]) == len(data[s]) for s in CW.SECTORS)
    return {s: [(tick, t, y) for tick, (t, y) in zip(times[s], data[s])] for s in CW.SECTORS}


def grid(sector, phase, uncertainty):
    halfwidth = 300 if sector == 46 else 100
    # Worst edges belong to the first and last phase of the closed cell.
    # Open support margins are computed in the original, unshifted times.
    left = phase*300*SCALE
    right = left+300*SCALE
    radius = (uncertainty+halfwidth)*SCALE
    slots = defaultdict(lambda: [[], []])
    for tick, t, y in observations()[sector]:
        lo, hi = tick-radius-right, tick+radius-left
        k = lo//CHIP
        if lo > k*CHIP and hi < (k+1)*CHIP:
            slots[k//2][k % 2].append((t, y))
    blocks = defaultdict(lambda: defaultdict(list))
    for k, pair in sorted(slots.items()):
        if min(map(len, pair)) < 2:
            continue
        base = pair[0][0][0]
        centers = [CW.mean(t-base for t, _ in p) for p in pair]
        var = fsum((t-base-a)**2 for p, a in zip(pair, centers) for t, _ in p)
        d = (centers[0]-centers[1])/var
        weights = [(t, y, e/len(p)-d*(t-base-a))
                   for p, a, e in zip(pair, centers, (1, -1)) for t, y in p]
        blocks[k//30][k % 15].append(weights)
    result = []
    for key, cells in sorted(blocks.items()):
        if len(cells) == 15:
            separate = []
            for j in range(15):
                for group in cells[j]:
                    separate.append((j, [(t, y, v/len(cells[j])) for t, y, v in group]))
            result.append(sorted(separate, key=lambda v: v[1][0][0]))
    return result


def summary(cell, tau, smooth):
    # Each cell occupies a disjoint interval [a,b]. Sum the stationary
    # kernel inside it and store two endpoint moments at either end.
    a, b = cell[0][0], cell[-1][0]
    variance = fsum(w*w for t, y, w in cell)
    if tau == 0:
        return a, b, variance, 0., 0., 0., 0.
    head = head1 = tail = tail1 = 0.
    for i, (t, y, w) in enumerate(cell):
        x, z = (t-a)/tau, (b-t)/tau
        s, u = w*exp(-x), w*exp(-z)
        head += s
        head1 += x*s
        tail += u
        tail1 += z*u
        for old, _, prev in cell[:i]:
            h = (t-old)/tau
            variance += 2*w*prev*exp(-h)*(1+h if smooth else 1)
    return a, b, variance, head, head1, tail, tail1


def project(components, signs, smooth, tau):
    # Compose disjoint intervals exactly in time order. For a gap h,
    # K=e^(-h)(1+h) requires both zeroth and first moments.
    a = components[0][1][0]
    b = components[-1][1][1]
    v = head = head1 = tail = tail1 = 0.
    prev = a
    for i, (left, right, var, x, y, z, t) in components:
        c = signs[i]
        v += var
        if not tau:
            continue
        gap = (left-prev)/tau
        crossed = tail*x
        if smooth:
            crossed += gap*tail*x+tail1*x+tail*y
        v += 2*c*exp(-gap)*crossed
        span = (right-prev)/tau
        factor = exp(-span)
        tail, tail1 = factor*tail+c*z, factor*(tail1+tail*span)+c*t
        distance = (left-a)/tau
        factor = c*exp(-distance)
        head += factor*x
        head1 += factor*(y+x*distance)
        prev = right
    return a, b, v, head, head1, tail, tail1


def block_shape(summaries, signs, tau, smooth):
    states = [project(q, signs, smooth, tau) for q in summaries]
    d = len(states)
    cov = [[0.]*d for _ in states]
    for i, (a, b, v, x, y, _, _) in enumerate(states):
        cov[i][i] = v
        if tau:
            for j in range(i):
                _, last, _, _, _, z, t = states[j]
                gap = (a-last)/tau
                val = x*z
                if smooth:
                    val += gap*x*z+y*z+x*t
                cov[i][j] = cov[j][i] = exp(-gap)*val
    logdet = 2*fsum(log(row[-1]) for row in CW.fc.factor(cov))
    mean = fsum(map(fsum, cov))/d
    return exp((logdet-d*log(mean))/(2*(d-1)))


def verify(row):
    edge, phase = int(row["edge"]), int(row["phase"])
    assert int(row["offset"]) == 300*phase+150
    cuts = {q: [[] for _ in CW.CODES] for q in (1, 288)}
    for s in CW.SECTORS:
        groups = grid(s, phase, edge)
        d = len(groups)
        assert d >= 5 and d == int(row[f"blocks{s}"])
        assert sum(len(slot) for block in groups for _, slot in block) == int(row[f"frames{s}"])
        scores = []
        for block in groups:
            estimate = [0.]*15
            for j, cell in block:
                estimate[j] += fsum(y*v for _, y, v in cell)
            scores.append(estimate)
        summarized = {(h*3600, kind == "smooth"): [
            [(j, summary(cell, h*3600, kind == "smooth")) for j, cell in block]
            for block in groups] for kind, h in cp.KERNELS}
        for part, subset in CW.PARTS.items():
            filtered = {key: [[v for v in block if v[0] in subset] for block in grid_]
                        for key, grid_ in summarized.items()}
            for m, signs in enumerate(CW.CODES):
                g = min(block_shape(components, signs, h, smooth)
                        for (h, smooth), components in filtered.items())
                avg, noise = CW.panel(scores, m, subset)
                for mult in cuts:
                    u = avg+cp.quantile(d-1, mult)*noise/g
                    cuts[mult][m].append((u, s, part))
    for mult, suffix in ((1, ""), (288, "288")):
        b, m, s, p = max((u, m, sec, part) for m, data in enumerate(cuts[mult])
                         for u, sec, part in [min(data)])
        assert int(row["word"+suffix]) == m and int(row["sector"+suffix]) == s
        assert row["part"+suffix] == p
        CW.check(row["upper"+suffix], expm1(max(0., b)))
    return True


def main():
    args = ArgumentParser(description=__doc__)
    args.add_argument("--jobs", type=int, default=3)
    n = args.parse_args().jobs
    data = cp.table("continuous.csv")
    assert [(int(r["edge"]), int(r["phase"])) for r in data] == [
        (edge, j) for edge in (0, 120, 240) for j in range(288)]
    if n == 1:
        assert all(map(verify, data))
    else:
        with ProcessPoolExecutor(max_workers=n) as pool:
            assert all(pool.map(verify, data))
    for edge, phase, corrected in ((0, 30, 30), (120, 155, 30), (240, 165, 165)):
        chosen = [row for row in data if int(row["edge"]) == edge]
        for key, idx in (("upper", phase), ("upper288", corrected)):
            best = max(chosen, key=lambda r: float(r[key]))
            assert int(best["phase"]) == idx
            print(edge, key, best[key], idx)
    print("Continuous OK: 864 cells, 13824 word-cell pairs, 55296 panel bounds.")


if __name__ == "__main__":
    main()
