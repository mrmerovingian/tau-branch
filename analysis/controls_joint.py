"""A shared-amplitude matched filter as a sensitivity check, not a discovery test.
Each retained exposure gets unit weight. The five-comparator threshold is frozen.
"""
import numpy as np
if __package__:
    from .controls import AMPS, DAY, GROUPS, PHASES, SECTORS, design, photometry, store
else:
    from controls import AMPS, DAY, GROUPS, PHASES, SECTORS, design, photometry, store


def calculate():
    fixed, frames = photometry()
    fits, summary = [], []
    for degree in (0, 1):
        sector = {}
        for s in SECTORS:
            t, T, y = frames[s]
            R = design(t, T, 0, degree)
            norm2 = 1 / np.einsum('ij,ij->i', R, R)
            PT = norm2[:, None] * R
            sector[s] = norm2, PT, T, {g: PT @ y[g] for g in GROUPS}
        D = sum(v[0] for v in sector.values())
        length = np.sqrt(D)
        baseline = {}
        for group in GROUPS:
            numerator = sum(v[3][group] for v in sector.values())
            score = numerator / length[:, None]
            k = score.argmax(axis=0)
            maxima = score.max(axis=0)
            threshold = max(maxima[1:])
            for j, idx in enumerate(fixed):
                fits.append((group, degree, idx, k[j], maxima[j] / length[k[j]],
                             maxima[j], 1 + sum(maxima > maxima[j]), threshold))
            baseline[group] = numerator[:, 0, None], threshold
        # Template-only experiment isolates phase selection on a flat light curve.
        baseline['flat'] = (0., 0.)
        for a in AMPS:
            delta = sum(PT @ np.log1p(a * T) for _, PT, T, _ in sector.values())
            for group, (data, threshold) in baseline.items():
                scores = (data + delta) / length[:, None]
                k = scores.argmax(axis=0)
                high = scores.max(axis=0)
                dt = (PHASES[k] - PHASES + DAY / 2) % DAY - DAY / 2
                estimate = np.expm1(high / length[k])
                at_true = np.expm1(np.diag(data + delta) / D)
                above = high > threshold
                aligned = abs(dt) <= 600
                accurate = abs(estimate - a) <= .2 * a
                summary.append((group, degree, a, sum(above), sum(aligned), sum(accurate),
                                sum(above & aligned & accurate), np.median(estimate),
                                np.median(abs(dt)), np.median(at_true)))
    return fits, summary


if __name__ == '__main__':
    fits, summary = calculate()
    store('controls-joint', 'group degree idx i b score rank threshold', fits)
    store('controls-recovery', 'group degree amplitude above aligned accurate recovered '
          'median_fit median_delay median_true', summary)
