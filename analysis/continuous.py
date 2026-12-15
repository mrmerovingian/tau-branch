"""Uniform phase-cell upper limits for a single repeated TESS word.

Use the exact recorded decimals for exposure support tests. Covariances and
affine drifts use the measured nominal times, not the support envelopes.
Run python3 -B analysis/continuous.py [--jobs 4].
"""
import csv
from argparse import ArgumentParser
from concurrent.futures import ProcessPoolExecutor
from decimal import Decimal
from functools import lru_cache
from math import expm1

if __package__:
    from . import codeword as cw
    from .codephase import cutoff
else:
    import codeword as cw
    from codephase import cutoff


EDGES = (0, 120, 240)
CELL = 300
TICKS = 10**12


@lru_cache(None)
def observations():
    exact = {s: [] for s in cw.SECTORS}
    with (cw.OUT / "tess.csv").open() as f:
        for row in csv.DictReader(f):
            if int(row["quality"]) == 0:
                t = (Decimal(row["hjd"])-2459565)*cw.DAY*TICKS
                assert t == int(t)
                exact[int(row["sector"])].append(int(t))
    measurements = cw.ho.observations()
    for s in cw.SECTORS:
        assert len(exact[s]) == len(measurements[s])
        assert all(abs(time["hjd"]-(1565*cw.DAY+t/TICKS)) < .001
                   for t, (time, _) in zip(exact[s], measurements[s]))
    return {s: list(zip(exact[s], measurements[s])) for s in cw.SECTORS}


def protected_data(sector, offset, edge):
    # Strict inequalities at both ends, including uncertainty at phase
    # cell endpoints. Translation to codeword.ZERO preserves time lags.
    extent = (cw.ho.STEP[sector]//2+CELL//2+edge)*TICKS
    width = cw.HALF*TICKS
    result = []
    for exact, (clock, flux) in observations()[sector]:
        pos = (exact-offset*TICKS) % width
        if extent < pos < width-extent:
            result.append(({"hjd": clock["hjd"]+(73650-offset)}, flux))
    return result


def evaluate(task):
    edge, phase = task
    offset = phase*CELL+CELL//2
    counts, frames, values, guards = {}, {}, {}, []
    for s in cw.SECTORS:
        data = protected_data(s, offset, edge)
        groups = cw.cluster(data, s)
        counts[s] = len(groups)
        assert counts[s] >= 5
        frames[s] = sum(len(slot) for block in groups.values() for slot in block)
        values[s] = cw.contrasts(groups, cw.residuals(data, 0))
        guards.extend(cw.guard(data, groups, s)[1])
    row = dict(edge=edge, phase=phase, offset=offset, blocks46=counts[46], blocks91=counts[91],
               frames46=frames[46], frames91=frames[91])
    scores = [cw.tally(values, m) for m in range(16)]
    for mult, suffix in [(1, ""), (288, "288")]:
        bounds = [[] for _ in cw.WORDS]
        for r in guards:
            m, s, p = r["word"], r["sector"], r["part"]
            b, se = scores[m][s, p]
            h = cutoff(counts[s], mult)/r["g"]
            bounds[m].append((b+h*se, s, p))
        assert all(len(v) == 4 for v in bounds)
        best = [min(q) for q in bounds]
        word = max(range(16), key=lambda m: best[m][0])
        beta, sector, part = best[word]
        row.update({k+suffix: v for k, v in dict(word=word, sector=sector, part=part,
                                                  upper=expm1(max(0., beta))).items()})
    return row


def main():
    args = ArgumentParser(description=__doc__)
    args.add_argument("--jobs", type=int, default=3)
    n = args.parse_args().jobs
    # Edge 120 is the primary uncertainty budget.
    cases = [(e, p) for e in (120, 0, 240) for p in range(288)]
    rows = []
    with ProcessPoolExecutor(max_workers=n) as pool:
        results = pool.map(evaluate, cases) if n > 1 else map(evaluate, cases)
        for row in results:
            rows.append(row)
            if row["phase"] == 287:
                for k in ("upper", "upper288"):
                    print(row["edge"], k, max(rows[-288:], key=lambda r: r[k]), flush=True)
    rows.sort(key=lambda r: (r["edge"], r["phase"]))
    with (cw.OUT / "continuous.csv").open("w", encoding="utf-8", newline="") as f:
        out = csv.DictWriter(f, list(rows[0]), lineterminator="\n")
        out.writeheader()
        out.writerows(rows)


if __name__ == "__main__":
    main()
