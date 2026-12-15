"""Independent verification of TESS conditional sign bounds.

Regress after centering within each half. Rebuild conditional diagnostic
products in temporal order, with flip counts verified by exact fractions.
Run python3 -B tests/check_robust_time.py.
"""
import csv
import gzip
from collections import Counter, defaultdict
from fractions import Fraction
from functools import lru_cache
from math import expm1, fsum, isclose, log

if __package__:
    from . import check_codeword as ref
else:
    import check_codeword as ref


D = ref.DATA
STARS = (0, 2, 3, 4, 6, 8)
CLOCKS = (0, 60, 120, -1)
DAY = 86400


def equal(x, y):
    assert isclose(float(x), float(y), rel_tol=2e-9, abs_tol=3e-12), (x, y)


def read(suffix, columns):
    with (D/f"robust-time{suffix}.csv").open() as f:
        source = list(csv.DictReader(f))
    out = {tuple(int(r[k]) for k in columns): r for r in source}
    assert len(out) == len(source)
    return out


@lru_cache(None)
def rank(n, bias, changed):
    # Iterated convolution computes the mass of the count of nonnegative
    # latent errors. Up to 'changed' of these may be lost to replacements.
    weights = [Fraction(1)]
    p = Fraction(bias, 100)
    for _ in range(n):
        weights = [a*p+b*(1-p) for a, b in zip(weights+[0], [0]+weights)]
    ans = 0, -1.
    for k in range(1, n+1):
        risk = sum(weights[:k+changed])
        if risk <= Fraction(1, 40):
            ans = k, float(risk)
    return ans


def input_data():
    shifts = defaultdict(list)
    with (D/"tess.csv").open() as f:
        target = list(csv.DictReader(f))
    exact = defaultdict(list)
    for r in target:
        if int(r["quality"]) == 0:
            t = (Fraction(r["hjd"])-2459565)*DAY*10**12
            assert t.denominator == 1
            exact[int(r["sector"])].append(int(t))
    with gzip.open(D/"controls-flux.csv.gz", "rt") as f:
        for r in csv.DictReader(f):
            t = target[int(r["j"])]
            if int(r["idx"]) in STARS[1:] and not int(r["q"]) and not int(t["quality"]):
                shifts[int(r["idx"]), int(t["sector"])].append(
                    float(abs(Fraction(r["bjd"])-Fraction(t["bjd"]))*DAY))
    data = {}
    for sec, series in ref.ref.frames().items():
        assert len(exact[sec]) == len(series)
        data[sec] = [(t, dates["hjd"], [
            ref.mean(log(flux[j]/flux[k]) for k in STARS[1:] if k != j) for j in STARS])
            for t, (dates, flux) in zip(exact[sec], series)]
    return data, shifts


def blocks(series, sec, phase):
    # Test both endpoints directly. At phase -1 use the exact historical time.
    first, last = (73650, 73650) if phase < 0 else (300*phase, 300*(phase+1))
    half = (600 if sec == 46 else 200)//2
    unit = 10**12
    chip = 2880*unit
    accepted = defaultdict(lambda: [[], []])
    for t, hjd, y in series:
        left = t-(last+half+120)*unit
        right = t-(first-half-120)*unit
        j = left//chip
        if left > j*chip and right < (j+1)*chip:
            accepted[j//2][j % 2].append((hjd, y))
    sets = defaultdict(lambda: defaultdict(list))
    for k, pair in accepted.items():
        if min(map(len, pair)) >= 2:
            sets[k//30][k % 15].append(pair)
    out, slopes = [], defaultdict(list)
    for block, cells in sorted(sets.items()):
        if len(cells) != 15:
            continue
        values, norms = [], []
        for i in range(15):
            contrasts = []
            abssum = 0.
            for pair in cells[i]:
                t0 = pair[0][0][0]
                a, b = [ref.mean(t-t0 for t, _ in x) for x in pair]
                var = fsum((t-t0-center)**2 for arr, center in zip(pair, (a, b)) for t, _ in arr)
                abssum += fsum(abs(h/len(arr)-(a-b)*(t-t0-c)/var)
                                for arr, c, h in zip(pair, (a, b), (1, -1)) for t, _ in arr)
                channels = []
                for j, idx in enumerate(STARS):
                    drift = fsum((t-t0-c)*v[j] for arr, c in zip(pair, (a, b)) for t, v in arr)/var
                    slopes[idx].append(abs(drift)*DAY)
                    m1, m2 = (ref.mean(v[j] for t, v in arr) for arr in pair)
                    channels.append(m1-m2-drift*(a-b))
                contrasts.append(channels)
            values.append(list(map(ref.mean, zip(*contrasts))))
            norms.append(abssum/len(cells[i]))
        out.append((values, norms))
    return out, slopes


def validate(ph, data, rows, signs):
    sets = [blocks(data[s], s, ph) for s in ref.SECTORS]
    n46, n91 = [len(x) for x, _ in sets]
    n = n46+n91
    z = sets[0][0]+sets[1][0]
    ranked = defaultdict(dict)
    for part, ids in ref.PARTS.items():
        strength = [ref.mean(w[i] for i in ids)*.5/DAY for _, w in z]
        bias = {h: [v*(h if h >= 0 else (420 if j < n46 else 220))
                    for j, v in enumerate(strength)] for h in CLOCKS}
        for m, word in enumerate(ref.CODES):
            raw = [tuple(fsum(word[i]*grid[i][j] for i in ids)/len(ids) for grid, _ in z)
                   for j in range(len(STARS))]
            for clock, allowance in bias.items():
                ranked[clock][m, part] = sorted(
                    (x+q for x, q in zip(raw[0], allowance)), reverse=True)
                if ph >= 0:
                    for idx, vals in zip(STARS[1:], raw[1:]):
                        events = bytes(x < -q for x, q in zip(vals, allowance))
                        signs[idx, clock][events] += 1
    for clock, lookup in ranked.items():
        for percent in (50, 55, 60, 65):
            for lost in (0, 1):
                k, risk = rank(n, percent, lost)
                r = rows.pop((ph, percent, lost, clock))
                assert (int(r["n46"]), int(r["n91"]), int(r["rank"])) == (n46, n91, k)
                equal(r["risk"], risk)
                if k == 0:
                    assert float(r["upper"]) == -1 and int(r["word"]) == -1 and r["part"] == "none"
                else:
                    best = []
                    for m in range(16):
                        x, p = min((lookup[m, part][k-1], part) for part in ref.PARTS)
                        best.append((x, m, p))
                    b, m, p = max(best)
                    assert int(r["word"]) == m and r["part"] == p
                    equal(r["upper"], expm1(max(0., b)))
    return sets


@lru_cache(None)
def diagnostic(events, bias):
    m0, m1, m2 = 1., 1., 1.
    prior = None
    for sign in events:
        factor = 80/bias if sign else 20/(100-bias)
        m0 *= factor
        if prior == 1:
            m1 *= factor
        if prior == 0:
            m2 *= factor
        prior = sign
    return (m0+m1+m2)/3


def control(signs):
    tests = read("-check", ["idx", "clock", "bias", "fault"])
    for (idx, clock), hist in signs.items():
        nseq = sum(hist.values())
        assert nseq == 288*16*2
        count = sum(len(x)*n for x, n in hist.items())
        total = sum(sum(x)*n for x, n in hist.items())
        previous = sum(sum(x[:-1])*n for x, n in hist.items())
        both = sum(sum(a*b for a, b in zip(x[1:], x))*n for x, n in hist.items())
        for p in (50, 55, 60, 65):
            ideal = altered = 0.
            for seq, rep in hist.items():
                effects = [diagnostic(seq, p)]
                for k, sign in enumerate(seq):
                    effects.append(diagnostic(seq[:k]+bytes([1-sign])+seq[k+1:], p))
                ideal += rep*effects[0]
                altered += rep*min(effects)
            for change, amt in enumerate((ideal, altered)):
                row = tests.pop((idx, clock, p, change))
                equal(amt/nseq, row["evidence"])
                assert (nseq, count, total, previous, both) == tuple(
                    int(row[c]) for c in ("sequences", "signs", "neg", "previous", "after"))
    assert not tests


def exposures(observed, shifts):
    rows = read("-exposure", ["idx", "sector"])
    for sec, (_, slopes) in zip(ref.SECTORS, observed):
        for i in STARS[1:]:
            r = rows.pop((i, sec))
            gaps = shifts[i, sec]
            y = sorted(slopes[i])
            assert len(y) == int(r["visits"])
            assert int(r["frames"]) == len(gaps)
            assert int(r["above"]) == sum(v > .5 for v in y)
            equal(r["bjd_max_s"], max(gaps))
            equal(r["median"], (y[(len(y)-1)//2]+y[len(y)//2])/2)
            equal(r["q90"], y[(9*len(y)-1)//10])
    assert not rows


def main():
    data, offsets = input_data()
    cases = ["phase", "bias", "fault", "clock"]
    rows = read("", cases)
    fixed = read("-fixed", cases)
    assert len(rows) == 9216 and len(fixed) == 32
    hist = defaultdict(Counter)
    for ph in range(-1, 288):
        design = validate(ph, data, fixed if ph < 0 else rows, hist)
        if ph == 245:
            exposures(design, offsets)
    assert not rows and not fixed
    control(hist)
    print("Robust time OK: 9248 cases, 160 mixture diagnostics, 10 exposure checks.")


if __name__ == "__main__":
    main()
