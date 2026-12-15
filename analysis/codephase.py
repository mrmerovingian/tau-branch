"""Rebuild every phase of the fixed 3C 273 code experiment.

python3 -B analysis/codephase.py [--jobs 3]
No third-party modules. The codebook, filters and covariance class are
shared with analysis/codeword.py. Only the HJD phase origin changes.
"""
import csv
from argparse import ArgumentParser
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
from math import expm1

if __package__:
    from . import codeword as cw
else:
    import codeword as cw


@lru_cache(None)
def observations():
    return cw.ho.observations()


@lru_cache(None)
def cutoff(blocks, count):
    return cw.fc.critical(blocks-1, 4*count)


def phase_row(phase):
    offset = 150+300*phase
    shift = 73650-offset
    assert cw.ZERO == 1565*cw.DAY+73650
    # Constant translation reproduces the new phase without modifying
    # codeword.ZERO. Every kernel uses only time differences.
    counts, values, guards = {}, {}, []
    for s, raw in observations().items():
        data = [({"hjd": t["hjd"]+shift}, flux) for t, flux in raw]
        groups = cw.cluster(data, s)
        counts[s] = len(groups)
        assert counts[s] >= 6
        values[s] = cw.contrasts(groups, cw.residuals(data, 0))
        guards.extend(cw.guard(data, groups, s)[1])
    scores = {m: cw.tally(values, m) for m in range(len(cw.WORDS))}
    row = dict(phase=phase, offset=offset, blocks46=counts[46], blocks91=counts[91])
    for count, suffix in ((1, ""), (288, "288")):
        per_word = [[] for _ in cw.WORDS]
        for item in guards:
            s, m, p = item["sector"], item["word"], item["part"]
            b, se = scores[m][s, p]
            h = cutoff(counts[s], count)/item["g"]
            per_word[m].append((b+h*se, s, p))
        assert all(len(q) == 4 for q in per_word)
        cuts = [min(q) for q in per_word]
        best = max(range(len(cuts)), key=lambda j: cuts[j][0])
        beta, sector, part = cuts[best]
        row.update({key+suffix: value for key, value in dict(
            word=best, sector=sector, part=part, upper=expm1(max(0., beta))).items()})
    return row


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--jobs", type=int, default=3)
    n = parser.parse_args().jobs
    if n == 1:
        rows = list(map(phase_row, range(288)))
    else:
        with ProcessPoolExecutor(max_workers=n) as pool:
            rows = list(pool.map(phase_row, range(288)))
    with (cw.OUT / "codephase.csv").open("w", encoding="utf-8", newline="") as out:
        csvfile = csv.DictWriter(out, list(rows[0]), lineterminator="\n")
        csvfile.writeheader()
        csvfile.writerows(rows)
    for key in ("upper", "upper288"):
        print(key, "minimum", min(rows, key=lambda r: r[key]),
              "maximum", max(rows, key=lambda r: r[key]))


if __name__ == "__main__":
    main()
