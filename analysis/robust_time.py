"""Finite-sample upper limits under conditional sign bounds, TESS 3C 273.

Run python3 -B analysis/robust_time.py. No fit of a noise spectrum.
"""
import csv
import gzip
from collections import defaultdict
from decimal import Decimal
from functools import lru_cache
from math import ceil, comb, expm1, fsum
from statistics import median

if __package__:
    from . import continuous as ct
else:
    import continuous as ct


cw = ct.cw
SOURCES = cw.ho.STARS[1:]
PROBS = (50, 55, 60, 65)
CLOCKS = (0, 60, 120, -1)  # -1 uses 420/220 s, the entire permitted support
EDGE = 120
SLOPE = .5  # log flux per day, bound on deterministic trend
STUDY = 245


def save(key, rows):
    with (cw.OUT / f"robust-time{key}.csv").open("w", newline="", encoding="utf-8") as f:
        out = csv.DictWriter(f, list(rows[0]), lineterminator="\n")
        out.writeheader()
        out.writerows(rows)


def timing(sec, clock):
    return clock if clock >= 0 else cw.ho.STEP[sec]/2+EDGE


def layout(phase, sec):
    k = STUDY if phase == -1 else phase
    radius = 0 if phase == -1 else 150
    offset = 150+300*k
    shift = (STUDY-k)*300
    margin = (cw.ho.STEP[sec]//2+EDGE+radius)*ct.TICKS
    period = cw.HALF*ct.TICKS
    data = [({"hjd": clock["hjd"]+shift}, flux)
            for t, (clock, flux) in ct.observations()[sec]
            if margin < (t-offset*ct.TICKS) % period < period-margin]
    return data, cw.cluster(data, sec)


@lru_cache(None)
def cutoff(n, percent, faults):
    """kth largest of n. Count n-k+1-faults negative latent signs."""
    den = 100**n
    integer, k, tail = 0, 0, 0
    for i in range(n, 0, -1):
        integer += comb(n, i)*percent**i*(100-percent)**(n-i)
        if 40*integer > den:
            break
        k = n+1-i-faults
        tail = integer
    if k <= 0:
        return 0, -1.
    return k, tail/den


def limit(phase, n46, n91, adjusted, clock, prob, faults):
    k, risk = cutoff(n46+n91, prob, faults)
    if k:
        summaries = []
        for m in range(len(cw.WORDS)):
            cuts = [(sorted(adjusted[m, a])[-k], a) for a in cw.PARTS]
            value, label = min(cuts)
            summaries.append((value, m, label))
        beta, word, part = max(summaries)
        upper = expm1(max(0., beta))
    else:
        upper, word, part = -1., -1, "none"
    return dict(phase=phase, bias=prob, fault=faults, clock=clock,
                n46=n46, n91=n91, rank=k, risk=risk, word=word, part=part, upper=upper)


def series(phase):
    panel = defaultdict(list)
    counts = {}
    for sec in cw.SECTORS:
        data, groups = layout(phase, sec)
        counts[sec] = len(groups)
        fields = [(0, cw.residuals(data, 0))]
        if phase >= 0:
            for idx in SOURCES:
                # Leave the quasar out of every comparison-star reference.
                fields.append((idx, [f[idx]-fsum(f[k] for k in SOURCES if k != idx)/4
                                     for _, f in data]))
        norms = [[fsum(abs(w) for _, w in slot) for slot in g] for g in groups.values()]
        for name, subset in cw.PARTS.items():
            factors = [fsum(z[j] for j in subset)*SLOPE/(cw.DAY*len(subset)) for z in norms]
            for idx, y in fields:
                blocks = cw.contrasts(groups, y)
                for m, signs in enumerate(cw.WORDS):
                    slot = panel[idx, m, name]
                    for x, factor in zip(blocks, factors):
                        score = fsum(x[j]*signs[j] for j in subset)/len(subset)
                        slot.append((score, sec, factor))
    return panel, counts


@lru_cache(None)
def bets(n, mask, bias):
    """Average three prespecified bets on the next negative outcome."""
    p = bias/100
    neg = mask.bit_count()
    prev = (mask << 1) & ((1 << n)-1)
    runs = (mask & prev).bit_count()
    trials = prev.bit_count()
    alt = neg-(mask & 1)-runs
    def value(total, wins):
        return (.8/p)**wins*(.2/(1-p))**(total-wins)
    return (value(n, neg)+value(trials, runs)+value(n-1-trials, alt))/3


@lru_cache(None)
def least_bet(n, mask, bias):
    return min(bets(n, mask, bias), *(bets(n, mask ^ (1 << i), bias) for i in range(n)))


def checks(hist):
    rows = []
    for idx in SOURCES:
        for clock in CLOCKS:
            seq = hist[idx, clock]
            nseq = sum(seq.values())
            total = nneg = nprev = after = 0
            for (n, mask), rep in seq.items():
                neg = mask.bit_count()
                total += n*rep
                nneg += neg*rep
                nprev += (neg-(mask >> (n-1)))*rep
                after += (mask & (mask << 1)).bit_count()*rep
            for bias in PROBS:
                for fault, test in enumerate((bets, least_bet)):
                    e = fsum(rep*test(n, mask, bias) for (n, mask), rep in seq.items())/nseq
                    rows.append(dict(idx=idx, clock=clock, bias=bias, fault=fault,
                                     sequences=nseq, signs=total, neg=nneg, previous=nprev,
                                     after=after, evidence=e))
    return rows


def exposure_checks():
    offsets = defaultdict(list)
    with (cw.OUT / "tess.csv").open() as f:
        obs = list(csv.DictReader(f))
    with gzip.open(cw.OUT / "controls-flux.csv.gz", "rt") as f:
        for r in csv.DictReader(f):
            idx = int(r["idx"])
            if idx not in SOURCES or int(r["q"]):
                continue
            target = obs[int(r["j"])]
            if int(target["quality"]):
                continue
            offsets[idx, int(target["sector"])].append(
                float(abs(Decimal(r["bjd"])-Decimal(target["bjd"]))*cw.DAY))
    rows = []
    for s in cw.SECTORS:
        frames, groups = layout(STUDY, s)
        for idx in SOURCES:
            y = [f[idx]-fsum(f[k] for k in SOURCES if k != idx)/4 for _, f in frames]
            slopes = []
            for block in groups.values():
                for slot in block:
                    visits = defaultdict(lambda: defaultdict(list))
                    for j, _ in slot:
                        t = frames[j][0]["hjd"]-cw.ZERO
                        k = int(t // cw.HALF)
                        visits[k//2][k % 2].append((t % cw.HALF, y[j]))
                    for groups_ in visits.values():
                        assert min(len(groups_[a]) for a in (0, 1)) >= 2
                        cross = power = 0.
                        for group in groups_.values():
                            mt = fsum(t for t, val in group)/len(group)
                            my = fsum(val for t, val in group)/len(group)
                            for t, val in group:
                                cross += (t-mt)*(val-my)
                                power += (t-mt)**2
                        slopes.append(abs(cross/power)*cw.DAY)
            slopes.sort()
            gap = offsets[idx, s]
            assert len(gap) == len(ct.observations()[s])
            rows.append(dict(idx=idx, sector=s, frames=len(gap), bjd_max_s=max(gap),
                             visits=len(slopes), median=median(slopes),
                             q90=slopes[ceil(.9*len(slopes))-1],
                             above=sum(v > SLOPE for v in slopes)))
    return rows


def main():
    all_rows, fixed = [], []
    hist = defaultdict(lambda: defaultdict(int))
    for phase in range(-1, 288):
        panel, counts = series(phase)
        for clock in CLOCKS:
            adjusted = {}
            for (idx, m, part), values in panel.items():
                signed = [v+factor*timing(s, clock) for v, s, factor in values]
                if idx == 0:
                    adjusted[m, part] = signed
                else:
                    mask = sum(1 << j for j, v in enumerate(signed) if v < 0)
                    hist[idx, clock][len(signed), mask] += 1
            for prob in PROBS:
                for faults in (0, 1):
                    r = limit(phase, counts[46], counts[91], adjusted, clock, prob, faults)
                    (fixed if phase < 0 else all_rows).append(r)
    save("", all_rows)
    save("-fixed", fixed)
    for k in PROBS:
        z = [r for r in all_rows if r["bias"] == k and r["fault"] and r["clock"] == 120]
        print(k, "unbounded:", sum(not r["rank"] for r in z),
              "largest finite:", max(z, key=lambda r:r["upper"]), flush=True)
    save("-exposure", exposure_checks())
    save("-check", checks(hist))


if __name__ == "__main__":
    main()
