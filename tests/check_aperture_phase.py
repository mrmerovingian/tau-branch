"""Recompute TESS phase transfer using block QR on observations and templates."""
from decimal import Decimal
import gzip
import numpy as np

if __package__:
    from .check_aperture import DATA, RADII, PHASE, photometry, table
else:
    from check_aperture import DATA, RADII, PHASE, photometry, table


NS = 1_000_000_000
DAY = 86400 * NS


def read(sector):
    rows = [r for r in table("tess-pixels") if int(r["sector"]) == sector]
    ids = [int(r["i"]) for r in rows if r["sky"] == r["quality"] == "0"]
    with gzip.open(DATA / f"tess-pixels-{sector}.f32.gz") as f:
        pixels = np.frombuffer(f.read(), dtype="<f4").reshape(len(rows), 242)[ids, :121]
    measure, _, profiles = photometry(float(rows[0]["x"]), float(rows[0]["y"]))
    f = measure(pixels.astype(float))
    y = f / (np.median(f[:, 1]) * measure(profiles)[1])
    # Keep all timestamps and box intersections exact up to normalization.
    time = [(Decimal(rows[i]["hjd"]) - 2458000) * DAY for i in ids]
    assert all(t == int(t) for t in time)
    time = np.asarray(time, dtype=np.int64)
    length = (600 if sector == 46 else 200) * NS
    d = (time[:, None] % DAY - PHASE * NS + DAY // 4) % DAY - DAY // 4
    coverage = np.minimum(d + length // 2, DAY // 2) - np.maximum(d - length // 2, 0)
    return time, np.column_stack([y, np.maximum(coverage, 0) / length])


def project(time, all_values, hour):
    days = (time - hour * 3600 * NS) // DAY
    cross = np.zeros((2, len(PHASE), 3))
    norms = np.zeros((2, len(PHASE)))
    linear = np.zeros_like(cross[0])
    linear_norm = np.zeros_like(norms[0])
    # Form actual residuals. A one-sample block contributes zero at either degree.
    for ix in np.split(np.arange(len(time)), np.flatnonzero(np.diff(days)) + 1):
        t = (time[ix] - time[ix[0]]) / DAY
        Q, _ = np.linalg.qr(np.column_stack((np.ones(t.size), t)))
        original = all_values[ix]
        if t.size > 1:
            # Compute the isolated slope projection from the centered times.
            direction = t - t.mean()
            coeff = direction @ original / np.linalg.norm(direction)
            linear += np.outer(coeff[3:], coeff[:3])
            linear_norm += coeff[3:]**2
        for degree in (0, 1):
            basis = Q[:, :degree + 1]
            residual = original - basis @ (basis.T @ original)
            y, templates = residual[:, :3], residual[:, 3:]
            cross[degree] += templates.T @ y
            norms[degree] += np.einsum("ij,ij->j", templates, templates)
    assert norms.min() > 0 and np.all(norms[0] >= norms[1])
    amplitudes = cross / norms[:, :, None]
    phases = (cross / np.sqrt(norms[:, :, None])).argmax(axis=1)
    # In a mean-only fit, contribution of the removed linear component at the
    # same phase. This uses orthogonal nested projections, not two fitted peaks.
    slope = linear / norms[0, :, None]
    fraction = norms[1] / norms[0]
    np.testing.assert_allclose(linear_norm / norms[0] + fraction, 1., atol=2e-13, rtol=0)
    np.testing.assert_allclose(slope + fraction[:, None] * amplitudes[1], amplitudes[0],
                               atol=2e-13, rtol=0)
    assert np.max(abs(amplitudes[:, :144] + amplitudes[:, 144:])) < 1e-12
    return phases, amplitudes, slope, fraction


def check():
    data = table("aperture-phase")
    target = {(int(r["hour"]), int(r["degree"]), float(r["radius"])): r for r in data}
    assert len(target) == len(data) == 144
    samples = [read(s) for s in (46, 91)]
    counts = np.zeros((2, 3, 3), dtype=int)
    dev = 0.
    for hour in range(24):
        (i, a, slope46, f46), (j, b, slope91, f91) = [project(t, y, hour) for t, y in samples]
        for degree in (0, 1):
            for k, radius in enumerate(RADII):
                row = target[hour, degree, radius]
                u, v = i[degree, k], j[degree, k]
                assert u == int(row["i46"]) and v == int(row["i91"])
                measured = [a[degree, u, k], b[degree, u, k], b[degree, v, k], a[degree, v, k]]
                reference = [float(row[key]) for key in ("fit46", "to91", "fit91", "to46")]
                dev = max(dev, max(abs(x - y) for x, y in zip(measured, reference)))
                positive = [measured[1] > 0, measured[3] > 0]
                counts[degree, k] += [*positive, all(positive)]
                if degree == 0 and hour == 0 and k == 1:
                    assert (u, v, i[1, k], j[1, k]) == (143, 2, 23, 61)
                    np.testing.assert_allclose([f91[u], f46[v]], [.28553, .31311],
                                               atol=5e-6, rtol=0)
                    decomposition = [[measured[1], slope91[u, k], f91[u]*b[1, u, k], b[1, u, k]],
                                     [measured[3], slope46[v, k], f46[v]*a[1, v, k], a[1, v, k]]]
                    np.testing.assert_allclose(np.array(decomposition)*100,
                                               [[-.30137, -.26615, -.03521, -.12332],
                                                [-.27964, -.28050, .00086, .00275]],
                                               atol=5e-6, rtol=0)
                    print("R=2, hour=0, transfers 46->91 and 91->46")
                    print("mean only:", measured[1], measured[3])
                    print("slope contribution:", slope91[u, k], slope46[v, k])
                    print("detrended at the same phases:", b[1, u, k], a[1, v, k])
    assert dev < 1e-9, dev
    np.testing.assert_array_equal(counts, [[[0, 7, 0], [0, 0, 0], [0, 0, 0]],
                                           [[22, 18, 16], [20, 14, 12], [19, 13, 10]]])
    print("OK: 144 rows, maximum amplitude difference", dev)


if __name__ == "__main__":
    check()
