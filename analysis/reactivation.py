"""Repeated CL AGN, Dong et al. 2026, ApJ 1006, 133 (CC BY 4.0).

Tables 1 and 2 of https://doi.org/10.3847/1538-4357/ae8095 were reduced
to the columns in reactivation-spectra.csv and reactivation-mir.csv.
See notes/reactivation.md for definitions and experimental limitations.
"""
import csv
from decimal import Decimal
from pathlib import Path

DATA = Path(__file__).resolve().parents[1] / "data"


def read(suffix):
    with (DATA / f"reactivation{suffix}.csv").open(encoding="utf-8") as stream:
        return list(csv.DictReader(stream))


def save(suffix, rows):
    path = DATA / f"reactivation{suffix}.csv"
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def units(value):
    """Integer hundredths of a dex or a magnitude. Preserve strict ties."""
    scaled = Decimal(value) * 100
    assert scaled == int(scaled)
    return int(scaled)


def bounds(obj, t):
    # Maximise/minimise each bright minus dim gap over a rectangular box.
    bright, dim = [], []
    for i in (1, 2, 3):
        x = units(obj[f"log{i}"])
        err = t * units(obj[f"err{i}"])
        group = bright if (i == 2) == bool(int(obj["peak"])) else dim
        group.append((x - err, x + err))
    lo = max(item[0] for item in dim)
    hi = min(item[1] for item in bright)
    separation = min(item[0] for item in bright) - max(item[1] for item in dim)
    assert lo < hi
    span = (int(obj["mjd3"]) - int(obj["mjd1"])) / (1 + float(obj["z"]))
    return dict(name=obj["name"], t=t, line=obj["line"], span_days=round(span, 5),
                sep=separation / 100, factor=round(10 ** (separation / 100), 9),
                lo=lo / 100, hi=hi / 100)


def threshold(triples, t, b):
    # Candidate open intervals have integer endpoints. At a common endpoint
    # neither abutting interval contains the point, so a midpoint suffices.
    intervals = [(round(obj["lo"] * 100) - b, round(obj["hi"] * 100) + b)
                 for obj in triples if obj["line"] == "Hb"]
    edges = sorted({x for pair in intervals for x in pair})

    def count(double_x):
        return sum(2 * lo < double_x < 2 * hi for lo, hi in intervals)

    cells = [(count(lo + hi), hi - lo, lo, hi) for lo, hi in zip(edges, edges[1:])]
    n, _, left, right = max(cells)
    # Minimum number of threshold values allowing one assignment per object.
    # Greedy choice right-0.005 dex hits every remaining interval starting
    # strictly before this endpoint. Each witness is disjoint from later ones.
    levels, last = 0, None
    for lo, hi in sorted(intervals, key=lambda entry: entry[1]):
        if last is None or lo >= last:
            levels += 1
            last = hi
    # Remove budget b to report the critical budget itself.
    gap = max(lo for lo, _ in intervals) - min(hi for _, hi in intervals) + 2 * b
    return dict(t=t, budget=b / 100, n=len(intervals), at_one=count(-400),
                best=n, left=left / 100, right=right / 100,
                example=(left + right) / 200, critical=gap / 200, levels=levels)


def mir_pair(obj, spectrum, t):
    margin = [units(obj[f"w{i}"]) - t * units(obj[f"err{i}"]) for i in (1, 2)]
    rest = (int(obj["anchor"]) - int(spectrum["mjd3"])) / (1 + float(spectrum["z"]))
    return dict(name=obj["name"], t=t, gap_days=round(rest, 5),
                lower1=max(0, margin[0]) / 100, lower2=max(0, margin[1]) / 100,
                both=max(0, min(margin)) / 100)


def main():
    spectra = {obj["name"]: obj for obj in read("-spectra")}
    mir = read("-mir")
    assert len(spectra) == 22 and len(mir) == 14
    triples, tests, pairs = [], [], []
    for t in range(3):
        group = [bounds(o, t) for o in spectra.values() if o["log2"]]
        triples.extend(group)
        series = [threshold(group, t, b) for b in range(51)]
        tests.extend(series)
        turns = [mir_pair(o, spectra[o["name"]], t) for o in mir]
        pairs.extend(turns)
        print(f"t={t}, ordered {sum(o['sep'] > 0 for o in group)}/{len(group)}, "
              f"factor>2 {sum(o['factor'] > 2 for o in group)}, "
              f"at 1% {series[0]['at_one']}/18, best {series[0]['best']}/18, "
              f"b>{series[0]['critical']} dex, "
              f"MIR>0.30 {[o['name'] for o in turns if o['both'] > .3]}")
    save("", triples)
    save("-test", tests)
    save("-pairs", pairs)


if __name__ == "__main__":
    main()
