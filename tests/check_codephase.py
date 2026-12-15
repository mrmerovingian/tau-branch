"""Independent phase sweep via time-domain innovations and beta tails."""
import csv
from argparse import ArgumentParser
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
from math import exp, expm1, floor, fsum, lgamma, log

if __package__:
    from . import check_codeword as cw
else:
    import check_codeword as cw


KERNELS = (("white", 0), ("ou", 1), ("ou", 24), ("ou", 96), ("smooth", 24), ("smooth", 96))


@lru_cache(None)
def quantile(nu, family):
    # One-sided Student tail = I_{nu/(nu+t²)}(nu/2,1/2)/2.
    # Positive binomial series for (1-x)^(-1/2); z<0.70 on the search interval.
    a = nu/2
    c = exp(lgamma(a+.5)-lgamma(a)-lgamma(.5))/2
    lo, hi = 2., 50.
    for _ in range(56):
        t = (lo+hi)/2
        z = nu/(nu+t*t)
        w, series = 1., 1/a
        for j in range(1, 151):
            w *= (1-.5/j)*z
            series += w/(a+j)
        prob = c*z**a*series
        if prob*family*4 > .05:
            lo = t
        else:
            hi = t
    assert abs(prob*family*4-.05) < 1.e-12 and 2 < hi < 50
    return hi


@lru_cache(None)
def observed():
    return {s: [(clock["hjd"], fsum(log(f[0]/f[i]) for i in cw.ref.SOURCES[1:])/5)
                for clock, f in series] for s, series in cw.ref.frames().items()}


def grid(sector, phase):
    step = 600 if sector == 46 else 200
    center = 1565*86400+(phase+.5)*300
    halves = defaultdict(lambda: [[], []])
    for t, y in observed()[sector]:
        k = floor((t-center)/5760)
        x = (t-center)-5760*k-2880
        if step/2 <= abs(x) <= 2880-step/2:
            halves[k][x > 0].append((x, t, y))
    visits = defaultdict(lambda: [[] for _ in range(15)])
    for k, pair in halves.items():
        if min(map(len, pair)) < 2:
            continue
        # Fit a common slope to deviations from each half's own mean.
        # Remove that slope from the difference between the two means.
        a, b = [cw.mean(x for x, _, _ in side) for side in pair]
        denom = fsum((x-z)**2 for z, side in zip((a, b), pair) for x, _, _ in side)
        w = [(t, y, d/len(side)-(a-b)*(x-z)/denom)
             for side, z, d in zip(pair, (a, b), (1, -1)) for x, t, y in side]
        visits[k//30][k % 15].append(w)
    return [[[(t, y, v/len(cell)) for day in cell for t, y, v in day] for cell in row]
            for key, row in sorted(visits.items()) if all(row)]


def shape(weights):
    # Backwards propagation in the Gaussian Markov state, independently
    # for each 4- or 11-position projection. No full-slot Gram matrix.
    factors = []
    n = len(weights)
    for model, tau in KERNELS:
        v = cw.fc.covariance(weights, model, tau)
        lower = cw.fc.factor(v)
        logdet = 2*fsum(log(row[-1]) for row in lower)
        logvar = log(fsum(map(fsum, v))/n)
        factors.append(exp((logdet-n*logvar)/(2*(n-1))))
    return min(factors)


def verify(row):
    phase = int(row["phase"])
    assert int(row["offset"]) == 150+300*phase
    grid46, grid91 = (grid(s, phase) for s in cw.SECTORS)
    all_bounds = defaultdict(list)
    for m, code in enumerate(cw.CODES):
        per_word = defaultdict(list)
        for s, design in zip(cw.SECTORS, (grid46, grid91)):
            d = len(design)
            assert d == int(row[f"blocks{s}"]) and d >= 6
            for part, positions in cw.PARTS.items():
                weights, fit = [], []
                for block in design:
                    events = sorted((t, y, code[i]*w/len(positions)) for i in positions
                                    for t, y, w in block[i])
                    weights.append([(t, w) for t, y, w in events])
                    fit.append(fsum(y*w for t, y, w in events))
                g = shape(weights)
                b = cw.mean(fit)
                e = (fsum((x-b)**2 for x in fit)/(d*(d-1)))**.5
                for mult in (1, 288):
                    u = b+e*quantile(d-1, mult)/g
                    per_word[mult].append((u, s, part))
        for mult in (1, 288):
            u, s, part = min(per_word[mult])
            all_bounds[mult].append((u, m, s, part))
    for mult, suffix in ((1, ""), (288, "288")):
        u, m, s, part = max(all_bounds[mult])
        cw.check(row["upper"+suffix], expm1(max(u, 0.)))
        assert m == int(row["word"+suffix]) and s == int(row["sector"+suffix])
        assert part == row["part"+suffix]
    assert float(row["upper288"]) > float(row["upper"]) > 0
    return len(grid46), len(grid91)


def table(name):
    with (cw.DATA / name).open() as f:
        return list(csv.DictReader(f))


def main():
    args = ArgumentParser(description=__doc__)
    args.add_argument("--jobs", type=int, default=3)
    n = args.parse_args().jobs
    rows = table("codephase.csv")
    assert [int(r["phase"]) for r in rows] == list(range(288))
    if n == 1:
        sizes = list(map(verify, rows))
    else:
        with ProcessPoolExecutor(max_workers=n) as pool:
            sizes = list(pool.map(verify, rows))
    assert Counter(i for i, _ in sizes) == {6:8, 7:56, 8:134, 9:85, 10:5}
    assert Counter(j for _, j in sizes) == {6:44, 7:74, 8:170}
    for key, name, specific, value, extrema in (
        ("upper", "codeword-limit.csv", "rho", "0", (137, 45)),
        ("upper288", "codeword-selection.csv", "mode", "scan288", (278, 31)),
    ):
        cw.check(rows[245][key], max(float(r["upper"]) for r in table(name) if r[specific] == value))
        cuts = [float(r[key]) for r in rows]
        assert (cuts.index(min(cuts)), cuts.index(max(cuts))) == extrema
        print(key, "min", min(cuts), "max", max(cuts))
    print("Codephase OK: 288 phase origins, 4608 word-phase cases, 18432 panel bounds.")


if __name__ == "__main__":
    main()
