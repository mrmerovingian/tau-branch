"""One calibrated, finite exposure on the receiver's clock. See notes/detector.md."""
import csv
import math
from bisect import bisect_left, bisect_right
from itertools import groupby
from pathlib import Path

DATA = Path(__file__).resolve().parents[1] / "data"
ALPHA = 1e-6
WIDTH = 0.02
CLOCK_ERROR = 0.0025
DARK_COUNT = 4
NOISE = 1e-7  # field-equivalent standard deviation per exposure
SIGMA = 4 * NOISE / ALPHA * math.sqrt(1 + 1 / DARK_COUNT)
SERIES = {"transit": ("duration", "dose"), "tail": ("k", "energy")}


def table(name):
    with (DATA / (name + ".csv")).open(encoding="utf8", newline="") as src:
        for row in csv.DictReader(src):
            yield {k: v if k == "control" else float(v) for k, v in row.items()}


def at(t, y, x):
    if not t[0] <= x <= t[-1]:
        raise ValueError("exposure outside the simulated clock interval")
    i = max(1, bisect_left(t, x))
    u = (x - t[i - 1]) / (t[i] - t[i - 1])
    return (1 - u) * y[i - 1] + u * y[i]


def exposure(t, y, center, width=WIDTH):
    """Exact box average of the linearly interpolated trace."""
    if width <= 0:
        raise ValueError("nonpositive exposure")
    a, b = center - width / 2, center + width / 2
    left, right = bisect_right(t, a), bisect_left(t, b)
    x = [a] + t[left:right] + [b]
    v = [at(t, y, a)] + y[left:right] + [at(t, y, b)]
    return math.fsum((x[i] - x[i-1]) * (v[i] + v[i-1])
                     for i in range(1, len(x))) / (2 * width)


def mean_floor(t, y, center, error=CLOCK_ERROR, width=WIDTH):
    """Minimum over all clock offsets. The moving mean is piecewise quadratic."""
    lo, hi = center - error, center + error
    if error < 0 or width <= 0:
        raise ValueError("invalid timing")
    half = width / 2
    knots = {lo, hi}
    for edge in (-half, half):
        knots.update(x - edge for x in t if lo < x - edge < hi)
    ordered = sorted(knots)
    deriv = [at(t, y, x + half) - at(t, y, x - half) for x in ordered]
    for a, b, da, db in zip(ordered, ordered[1:], deriv, deriv[1:]):
        if da < 0 < db:
            knots.add(a - da * (b - a) / (db - da))
    return min(exposure(t, y, x, width) for x in knots)


def decision(mean, sigma=SIGMA):
    """Bayes error, TV of the two readouts, and error with a fixed sign rule."""
    if sigma < 0:
        raise ValueError("negative noise")
    if not sigma:
        if not mean:
            return 0.5, 0., 0.5
        return 0., 1., float(mean < 0)
    z = mean / (sigma * math.sqrt(2))
    return math.erfc(abs(z))/2, math.erf(abs(z)), math.erfc(z)/2


def calculate():
    results, controls = [], []
    baseline = next(r["arrival"] for r in table("transit") if r["dose"] == 0)
    for family, names in SERIES.items():
        def key(row):
            return tuple(row[n] for n in names)

        summary = list(table("tail-transit" if family == "tail" else "transit"))
        main = {key(r): r for r in summary if r.get("control", "pair") == "pair"}
        extra = summary if family == "tail" else list(table("transit-checks"))
        for pair, group in groupby(table(family + "-wave"), key):
            meta = main[pair]
            rows = list(group)
            times = [r["time"] for r in rows]
            trace = [r["Y1"] for r in rows]
            if (meta["min_F4"] <= 0 or meta["join"] != .86 or times[0] != 0
                    or any(b <= a for a, b in zip(times, times[1:]))
                    or any(r["Y1"] != -r["Y0"] for r in rows)):
                raise ValueError(f"invalid clock or pair in {family} {pair}")
            # The noiseless arrival is an external calibration, not a noisy peak search.
            peak = meta["arrival"]
            if peak != times[trace.index(max(trace))]:
                raise ValueError("inconsistent calibration")
            mean = exposure(times, trace, peak)
            fixed = exposure(times, trace, baseline)
            floor = mean_floor(times, trace, peak)
            p, tv, _ = decision(mean)
            p_fixed, tv_fixed, p_fixed_sign = decision(fixed)
            identity = dict(family=family, duration="", dose="", k="", energy="")
            identity.update(zip(names, pair))
            results.append(dict(**identity, arrival=peak, delay=peak-baseline,
                                peak=max(trace), mean=mean, mean_fixed=fixed, sigma=SIGMA,
                                p=p, tv=tv, p_fixed=p_fixed, tv_fixed=tv_fixed,
                                p_fixed_sign=p_fixed_sign, mean_floor=floor,
                                p_worst=decision(floor)[2], p_square=.5, tv_square=0.))
            for row in extra:
                if key(row) != pair or row["control"] not in ("test_field", "mesh"):
                    continue
                if row["control"] == "mesh" and row["N"] != 1600:
                    continue
                controls.append(dict(**identity, control=row["control"], N=int(row["N"]),
                                     dt=peak-row["arrival"], dy=meta["peak"]-row["peak"]))
    return results, controls


def save(name, rows):
    with (DATA / (name + ".csv")).open("w", encoding="utf8", newline="") as dst:
        out = csv.DictWriter(dst, fieldnames=rows[0].keys(), lineterminator="\n")
        out.writeheader()
        for row in rows:
            out.writerow({k: format(v, ".13g") if isinstance(v, float) else v
                          for k, v in row.items()})


if __name__ == "__main__":
    cases, checks = calculate()
    save("detector", cases)
    save("detector-controls", checks)
    for field in ("delay", "mean", "p", "tv", "p_worst"):
        values = [r[field] for r in cases]
        print(f"{field}  {min(values):.10g} … {max(values):.10g}")
