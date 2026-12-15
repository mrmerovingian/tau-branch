"""Independent TESS photometry, overlap integral and direct pixel injections."""
import csv
from decimal import Decimal
import gzip
from pathlib import Path

import numpy as np

DATA = Path(__file__).resolve().parents[1] / "data"
RADII = (1.5, 2., 2.5)
WIDTHS = (1.4, 2., 2.6)
AMPS = (.005, .01, .02, .05, .10)
PHASE = np.arange(150, 86400, 300)


def table(name):
    with (DATA / (name + ".csv")).open() as f:
        return list(csv.DictReader(f))


def close(a, b, atol=2e-11):
    np.testing.assert_allclose(a, b, atol=atol, rtol=0)


def photometry(x, y):
    # Integrate in a single oversampled 352 by 352 image, bin back to pixels.
    yy, xx = np.indices((11, 11))
    dx, dy = xx.ravel() - x, yy.ravel() - y
    v = (np.arange(352) + .5) / 32 - .5
    rr = np.hypot(v[None, :] - x, v[:, None] - y)
    discs = np.column_stack([(rr <= r).reshape(11, 32, 11, 32).mean((1, 3)).ravel()
                             for r in RADII])
    use = (np.hypot(dx, dy) >= 3.5) & (np.hypot(dx, dy) <= 5)
    # Project the images onto a fitted sky plane then remove the plane.
    basis = np.column_stack((np.ones(121), dx, dy))
    design = basis[use]
    operator = np.linalg.solve(design.T @ design, design.T).T @ basis.T
    weights = discs.copy()
    weights[use] -= operator @ discs
    close(basis.T @ weights, 0.)

    def measure(images):
        return (images - images[:, use] @ operator) @ discs

    # Integrate the normalized Gaussian by product quadrature instead of erf.
    u, w = np.polynomial.legendre.leggauss(16)
    profiles = []
    for width in WIDTHS:
        var = width**2 / (8 * np.log(2))
        def density(z):
            integral = np.exp(-.5 * (z[:, None] + u / 2)**2 / var) @ (w / 2)
            return integral / np.sqrt(2 * np.pi * var)
        profiles.append(density(dx) * density(dy))
    return measure, weights, np.array(profiles)


def centered(time, values):
    days = (time // 86400).astype(int)
    groups = np.split(values, np.flatnonzero(np.diff(days)) + 1)
    return np.vstack([v - v.mean(axis=0) for v in groups])


def check_jumps(rows, sector, time, flux):
    guard, count = (420, 2) if sector == 46 else (220, 5)
    # Windows are closed. Enumerate both sides in each half-day separately.
    halves = np.arange(int(time.min() // 43200) - 2, int(time.max() // 43200) + 2)
    center = 43200 * halves[:, None] + PHASE - 150
    begin = np.searchsorted(time, center - 1800)
    end = np.searchsorted(time, center - guard, side="right")
    nextbegin = np.searchsorted(time, center + 300 + guard)
    nextend = np.searchsorted(time, center + 2100, side="right")
    ok = (end - begin >= count) & (nextend - nextbegin >= count)
    for i in range(288):
        quotients = []
        for j in np.flatnonzero(ok[:, i]):
            left = flux[begin[j, i]:end[j, i]].mean(axis=0)
            right = flux[nextbegin[j, i]:nextend[j, i]].mean(axis=0)
            quotients.append(left / right if halves[j] % 2 else right / left)
        q = np.asarray(quotients)
        n = len(q)
        # At least 75% must qualify. At most floor(n/4) can fail.
        upper = np.sort(q, axis=0)[n // 4]
        required = np.sort(np.exp(np.abs(np.log(q))), axis=0)[-1 - n // 4] - 1
        for k, r in enumerate(RADII):
            row = rows[sector, r, i]
            assert int(row["n"]) == n
            close([float(row["upper"]), float(row["required"])], [upper[k], required[k]])


def sector_data(sector, images, jumps):
    rows = [r for r in table("tess-pixels") if int(r["sector"]) == sector]
    with gzip.open(DATA / f"tess-pixels-{sector}.f32.gz", "rb") as f:
        raw = np.frombuffer(f.read(), dtype="<f4").reshape(len(rows), 242)
    use = [int(r["i"]) for r in rows if int(r["quality"]) == int(r["sky"]) == 0]
    assert len(use) == {46: 2589, 91: 5648}[sector]
    pix = raw[use, :121].astype(float)
    time = np.array([float((Decimal(rows[i]["hjd"]) - 2458000) * 86400) for i in use])
    x, y = float(rows[0]["x"]), float(rows[0]["y"])
    measure, weights, profiles = photometry(x, y)
    med = np.median(pix, axis=0)
    for k, r in enumerate(RADII):
        for ix in range(121):
            row = images[sector, r, ix % 11, ix // 11]
            close([float(row[key]) for key in ("x", "y", "median", "weight")],
                  [x, y, med[ix], weights[ix, k]])
    flux = measure(pix)
    assert flux.min() > 0.
    check_jumps(jumps, sector, time, flux)
    scale = np.median(flux[:, 1])
    length = {46: 600, 91: 200}[sector]
    # Lift each exposure to the closest bright half-cycle, then intersect intervals.
    d = ((time[:, None] - PHASE + 21600) % 86400) - 21600
    overlap = np.minimum(43200, d + length / 2) - np.maximum(0, d - length / 2)
    boxes = np.maximum(0, overlap) / length
    close(boxes[:, :144] + boxes[:, 144:], 1.)
    gains = measure(profiles)
    signal = centered(time, boxes)
    original = centered(time, flux / scale)
    direct = {}
    for j, profile in enumerate(profiles):
        for phase, amp in ((0, .005), (173, .02)):
            # Change all 121 observed pixel values before the sky fit.
            injected = pix + scale * amp * boxes[:, phase, None] * profile
            output = centered(time, measure(injected) / scale)
            close(output, original + amp * signal[:, phase, None] * gains[j])
            direct[j, phase, amp] = output
    return signal, original, gains, direct


def check():
    images = {(int(t["sector"]), float(t["radius"]), int(t["ix"]), int(t["iy"])): t
              for t in table("aperture-image")}
    jumps = {(int(t["sector"]), float(t["radius"]), int(t["i"])): t for t in table("aperture")}
    tests = {(float(t["radius"]), float(t["fwhm"]), float(t["amplitude"])): t
             for t in table("aperture-test")}
    assert (len(images), len(jumps), len(tests)) == (726, 1728, 45)
    sectors = [sector_data(s, images, jumps) for s in (46, 91)]
    for k, radius in enumerate(RADII):
        flux = np.concatenate([f[:, k] for _, f, _, _ in sectors])
        for j, width in enumerate(WIDTHS):
            gains = [g[j, k] for _, _, g, _ in sectors]
            model = np.vstack([sig * g[j, k] for sig, _, g, _ in sectors])
            norms = np.linalg.norm(model, axis=0)
            filters = (model / norms).T
            base = filters @ flux
            response = filters @ model
            for amplitude in AMPS:
                row = tests[radius, width, amplitude]
                close(gains, [float(row["gain46"]), float(row["gain91"])])
                assert int(row["null_i"]) == base.argmax()
                close(float(row["null_amp"]), base.max() / norms[base.argmax()])
                score = base[:, None] + amplitude * response
                if amplitude in (.005, .02):
                    phase = 0 if amplitude == .005 else 173
                    direct = np.concatenate([z[j, phase, amplitude][:, k] for _, _, _, z in sectors])
                    close(filters @ direct, score[:, phase])
                index = score.argmax(axis=0)
                best = score[index, np.arange(288)]
                fit = best / norms[index]
                shift = np.abs(PHASE - PHASE[index])
                errors = np.minimum(shift, 86400 - shift)
                above, timed = best > base.max(), errors <= 600
                valid = above & timed & (np.abs(fit / amplitude - 1) <= .2)
                for key, flags in (("above", above), ("timed", timed), ("recovered", valid)):
                    assert int(row[key]) == np.count_nonzero(flags)
                close([float(row[key]) for key in ("median_amp", "median_delay", "max_delay")],
                      [np.median(fit), np.median(errors), errors.max()])
    print("OK: 8237 frames, 726 pixel weights, 1728 jump rows, 45 x 288 phase trials.")
    print("Direct injections: 2 phases x 3 widths x 3 apertures in both sectors.")


if __name__ == "__main__":
    check()
