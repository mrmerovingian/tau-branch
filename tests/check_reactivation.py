"""Independent finite checks for the Dong et al. table reduction, no model import."""
import csv
import hashlib
from fractions import Fraction as F
from pathlib import Path

DATA = Path(__file__).resolve().parents[1] / "data"


def read(suffix, digest=None):
    text = (DATA / f"reactivation{suffix}.csv").read_text(encoding="utf-8")
    if digest:
        assert hashlib.sha256(text.encode()).hexdigest() == digest
    return list(csv.DictReader(text.splitlines()))


def keyed(rows, key, size):
    out = {key(r): r for r in rows}
    assert len(rows) == len(out) == size
    return out


def scale(x, n=100):
    scaled = n * F(x)
    assert scaled.denominator == 1
    return int(scaled)


def check_triples(sources, computed, t):
    intervals, ordered, twice = [], 0, 0
    for name, s in sources.items():
        if not s["log2"]:
            continue
        item = computed[name, t]
        assert item["line"] == s["line"]
        rest = (int(s["mjd3"]) - int(s["mjd1"])) / (1 + F(s["z"]))
        assert abs(rest - F(item["span_days"])) <= F(1, 200000)
        # Enumerate all eight corners, using bright/dim labels assigned
        # from the direction of the spectrum changes in section 3.1.
        corners = []
        for k in range(8):
            x, y, z = [F(s[f"log{j}"]) + (-1)**((k >> (j-1)) & 1) * t *
                       F(s[f"err{j}"]) for j in (1, 2, 3)]
            corners.append((max(x, z), y) if s["peak"] == "1" else (y, min(x, z)))
        a, b = min(u for u, v in corners), max(v for u, v in corners)
        delta = min(v - u for u, v in corners)
        assert (a, b) in corners and a < b
        assert (a, b, delta) == tuple(F(item[k]) for k in ("lo", "hi", "sep"))
        assert abs(float(item["factor"]) - 10 ** float(delta)) < 5.01e-10
        ordered += delta > 0
        twice += F(10) ** scale(delta) > 2 ** 100
        if s["line"] == "Hb":
            intervals.append((scale(a), scale(b)))
    assert (ordered, twice) == [(19, 8), (15, 4), (10, 3)][t]
    assert len(intervals) == 18
    return intervals


def check_thresholds(intervals, tests, t):
    for shift in range(51):
        row = tests[t, shift]
        pairs = sorted((2*(lo-shift), 2*(hi+shift)) for lo, hi in intervals)
        # In units of 0.005 dex, each nonempty intersection contains an
        # integer strict interior point. Count all such points by differences.
        histogram = [0] * 1201
        for a, b in pairs:
            assert -1100 < a < b < 100
            histogram[a+1101] += 1
            histogram[b+1100] -= 1
        for i in range(1, len(histogram)):
            histogram[i] += histogram[i-1]
        assert int(row["n"]) == 18
        assert int(row["at_one"]) == histogram[700]
        assert int(row["best"]) == max(histogram)
        left, right, example = (scale(row[k], 200) for k in ("left", "right", "example"))
        assert left < example < right and 2 * example == left + right
        assert min(histogram[left+1101:right+1100]) == max(histogram)
        # A longest chain of mutually disjoint open intervals gives a lower
        # bound. Check a matching upper bound by piercing from the leftmost
        # *start* of the rightmost interval, in reverse order.
        chain = []
        for i, (a, b) in enumerate(pairs):
            chain.append(1 + max([chain[j] for j in range(i) if pairs[j][1] <= a] or [0]))
        chosen = []
        for a, b in reversed(pairs):
            if not any(a < x < b for x in chosen):
                chosen.append(a+1)
        assert int(row["levels"]) == max(chain) == len(chosen)
        assert (len(chosen) == 1) == (F(row["budget"]) > F(row["critical"]))
        gap = max(a - b for a, _ in intervals for _, b in intervals)
        assert F(row["critical"]) == F(gap, 200)
        assert gap == (88, 73, 58)[t]
    assert int(tests[t, 0]["levels"]) == (5, 5, 4)[t]


def check_mir(sources, ir, computed, t):
    before = after = count = 0
    later = set()
    for name, visit in ir.items():
        row = computed[name, t]
        s = sources[name]
        distance = (int(visit["anchor"]) - int(s["mjd3"])) / (1 + F(s["z"]))
        assert abs(F(row["gap_days"]) - distance) <= F(1, 200000)
        before += distance < 0
        after += distance > 0
        lower = [max(F(visit[f"w{i}"]) - t*F(visit[f"err{i}"]), 0) for i in (1, 2)]
        assert lower == [F(row[f"lower{i}"]) for i in (1, 2)]
        assert F(row["both"]) == min(lower)
        if all(x > F(3, 10) for x in lower):
            count += 1
            if distance > 0:
                later.add(name)
    assert before == after == 6 and count == (5, 2, 1)[t]
    assert later == ({"J1028+2351", "J1053+3024"} if t == 0 else set())


def main():
    spectra = read("-spectra", "87c5927e36dae42f838b4c2a53aa80ab01e011f44c6febca7d1dcf4577113ece")
    infrared = read("-mir", "d4db064cc3d83f75419add1b946c29d47606fdc511eb177def77864e3c74fdcc")
    sources = keyed(spectra, lambda r: r["name"], 22)
    ir = keyed(infrared, lambda r: r["name"], 14)
    assert sum(int(r["new"]) for r in spectra) == 16
    assert {r["name"] for r in spectra if r["peak"] == "1"} == {
        "J0207-0609", "J1533+0110", "J2252+0109"}
    assert all(r["mjd1"] < r["mjd2"] < r["mjd3"] for r in spectra)
    assert {r["name"] for r in spectra if not r["log2"]} == {
        "J0745+3809", "J0927+0433", "J1638+2827"}
    obj = keyed(read(""), lambda r: (r["name"], int(r["t"])), 57)
    tests = keyed(read("-test"), lambda r: (int(r["t"]), scale(r["budget"])), 153)
    pairs = keyed(read("-pairs"), lambda r: (r["name"], int(r["t"])), 42)
    for t in range(3):
        check_thresholds(check_triples(sources, obj, t), tests, t)
        check_mir(sources, ir, pairs, t)
    print("Checked 22 nuclei, 57 spectral triples, 153 threshold fits, 42 MIR pairs.")


if __name__ == "__main__":
    main()
