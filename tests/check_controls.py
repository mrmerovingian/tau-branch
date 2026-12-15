"""Independent projection and flux-domain injections for the Sky Patrol controls."""
import csv
from decimal import Decimal
import gzip
from pathlib import Path

import numpy as np

DATA = Path(__file__).resolve().parents[1] / "data"
NS = 1_000_000_000
DAY = 86400 * NS
PHASE = np.arange(150, 86400, 300, dtype=np.int64)
IDS = (0, 2, 3, 4, 6, 8)
AMPS = (.0005, .001, .002, .003, .005, .01)
GROUPS = ("raw", "fixed", "all")


def read(name):
    with (DATA / (name + ".csv")).open() as f:
        return list(csv.DictReader(f))


def index(name, keys, expected):
    rows = read(name)
    data = {tuple(r[key] for key in keys.split()): r for r in rows}
    assert len(data) == len(rows) == expected
    return data


def check_numbers(row, keys, expected):
    numbers = [float(row[k]) for k in keys.split()]
    np.testing.assert_allclose(numbers, expected, rtol=0, atol=2e-11)


def sectors():
    measurements = read("tess")
    values = {}
    with gzip.open(DATA / "controls-flux.csv.gz", "rt") as f:
        for r in csv.DictReader(f):
            j = int(r["j"])
            assert r["q"] == measurements[j]["quality"]
            if not int(r["q"]):
                values[int(r["idx"]), j] = float(r["flux"])
    for s, length, available in [(46, 600, (0, 1, 2, 3, 4, 5, 6, 8)),
                                  (91, 200, (0, 2, 3, 4, 6, 7, 8))]:
        use = [j for j, r in enumerate(measurements) if int(r["sector"]) == s and not int(r["quality"])]
        assert len(use) == {46: 2589, 91: 5648}[s]
        flux = {i: np.array([values[i, j] for j in use]) for i in available}
        # Subtract the log of the geometric median pair in even-length series.
        logs = {}
        for i, v in flux.items():
            a, b = np.sort(v)[[(len(v)-1)//2, len(v)//2]]
            logs[i] = np.log(v / np.sqrt(a*b))
        curves = {}
        for g, pool in (("raw", ()), ("fixed", IDS), ("all", available)):
            result = []
            for i in IDS:
                if pool:
                    ranked = np.sort([logs[h] for h in pool if h != i], axis=0)
                    k = len(ranked)
                    reference = .5 * (ranked[k//2] + ranked[(k-1)//2])
                else:
                    reference = np.zeros(len(use))
                result.append(logs[i] - reference)
            curves[g] = np.column_stack(result)
        # Exact nominal exposure intersection with the nearest bright interval.
        time = np.array([int((Decimal(measurements[j]["hjd"])-2458000)*DAY) for j in use],
                        dtype=np.int64)
        d = (time[:, None] % DAY - PHASE*NS + DAY//4) % DAY - DAY//4
        half = length * NS // 2
        boxes = np.maximum(0, np.minimum(DAY//2, d+half)-np.maximum(0, d-half))/(2*half)
        np.testing.assert_allclose(boxes[:, :144] + boxes[:, 144:], 1., atol=1e-15, rtol=0)
        yield time, flux[0], boxes, curves


def remove(time, values, hour, degree):
    days = (time - hour*3600*NS)//DAY
    result = np.empty_like(values)
    for group in np.split(np.arange(len(time)), np.flatnonzero(np.diff(days))+1):
        local = (time[group]-time[group[0]])/DAY
        columns = np.vander(local, N=degree+1, increasing=True)
        Q, _ = np.linalg.qr(columns)
        v = values[group]
        result[group] = v - Q @ (Q.T @ v)
    return result


def estimate(sample, hour, degree):
    time, f, boxes, curves = sample
    projected = remove(time, boxes, hour, degree)
    norm2 = np.einsum("ij,ij->j", projected, projected)
    assert np.min(norm2) > 1.
    coefficients = {}
    injections = {}
    for g, y in curves.items():
        coefficients[g] = (projected.T @ remove(time, y, hour, degree))/norm2[:, None]
    if hour == 0:
        # Inject into linear target flux at all phases. None of the target's
        # references contains the target itself. The control threshold is fixed.
        for a in AMPS:
            altered = f[:, None] * (1 + a*boxes)
            logs = np.log(altered)
            logs -= np.median(logs, axis=0)
            direct = (projected.T @ remove(time, logs, hour, degree))/norm2[:, None]
            for g, y in curves.items():
                reference = curves["raw"][:, 0] - y[:, 0]
                coeff = projected.T @ remove(time, reference, hour, degree) / norm2
                injections[g, a] = direct - coeff[:, None]
    return coefficients, injections


def check():
    summary = index("controls", "group hour degree idx", 144)
    phase = index("controls-phase", "group hour degree i", 6912)
    tests = index("controls-test", "group degree amplitude", 36)
    samples = list(sectors())
    for hour in (0, 6, 12, 18):
        for degree in (0, 1):
            (b, u), (c, v) = [estimate(sample, hour, degree) for sample in samples]
            for g in GROUPS:
                prefix = (g, str(hour), str(degree))
                common = np.stack([b[g], c[g]]).min(axis=0)
                peak = common.max(axis=0)
                threshold = peak[1:].max()
                for j, idx in enumerate(IDS):
                    row = summary[prefix + (str(idx),)]
                    best = int(row["i"])
                    assert best == np.argmax(common[:, j])
                    assert int(row["rank"]) == 1 + sum(x > peak[j] for x in peak)
                    check_numbers(row, "b46 b91 score threshold",
                                  [b[g][best, j], c[g][best, j], peak[j], threshold])
                grid = np.array([[float(phase[prefix + (str(k),)][name])
                                  for name in ("b46", "b91", "max_other")] for k in range(288)])
                np.testing.assert_allclose(grid, np.c_[b[g][:, 0], c[g][:, 0], common[:, 1:].max(axis=1)],
                                           atol=2e-11, rtol=0)
                if hour:
                    continue
                for amp in AMPS:
                    row = tests[g, str(degree), str(amp)]
                    scores = np.stack([u[g, amp], v[g, amp]]).min(axis=0)
                    peaks = np.exp(scores.max(axis=0)) - 1
                    diff = np.abs(PHASE[scores.argmax(axis=0)] - PHASE)
                    delay = np.minimum(diff, 86400-diff)
                    above = peaks > np.expm1(threshold)
                    ok = above & (delay <= 600) & (peaks >= .8*amp) & (peaks <= 1.2*amp)
                    assert int(row["above"]) == np.count_nonzero(above)
                    assert int(row["recovered"]) == np.count_nonzero(ok)
                    check_numbers(row, "threshold median_fit median_delay",
                                  [threshold, np.median(peaks), np.median(delay)])
    print("OK: 144 extrema, 6912 phases, 36 x 288 injections in linear flux.")


if __name__ == "__main__":
    check()
