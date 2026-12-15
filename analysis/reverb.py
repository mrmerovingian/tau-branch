"""Conditional optical/IR delay scans for the two recorded AGNs (NumPy)."""
import csv
from pathlib import Path

import numpy as np


DATA = Path(__file__).resolve().parents[1] / 'data'
LAGS = np.arange(-600, 601, 10)
ZERO = int(np.where(LAGS == 0)[0][0])
# This size keeps binomial s.e. below .00044 near the 8-way threshold.
DRAWS = 32767
ALPHA = .05 / 8
NAMES = ('J1028+2351', 'J1053+3024')


def table(file):
    with (DATA / (file + '.csv')).open(encoding='ascii', newline='') as src:
        return list(csv.DictReader(src))


def save(file, rows):
    with (DATA / (file + '.csv')).open('w', encoding='ascii', newline='') as out:
        writer = csv.DictWriter(out, rows[0].keys(), lineterminator='\n')
        writer.writeheader()
        for row in rows:
            writer.writerow({k: format(v, '.12g') if isinstance(v, (float, np.floating)) else v
                             for k, v in row.items()})


def column(rows, key):
    return np.array([float(r[key]) for r in rows])


def difference(t, trend):
    # Eliminate one unknown level per band; optionally remove a slope too.
    d = np.eye(len(t))[1:]
    d[:, 0] = -1
    if trend:
        d = d[:-1] - ((t[1:-1] - t[0]) / (t[-1] - t[0]))[:, None] * d[-1]
    return d


def marginals(x, schedule, amplitude, noise2, trend, tau):
    d = difference(schedule, trend)
    k = amplitude**2 * np.exp(-np.abs(np.subtract.outer(schedule, schedule)) / tau)
    return d @ x, d @ (k + np.diag(noise2)) @ d.T, d


def model(optical, visits, ir, tau=300., rho=.8, floor=.04, raw=False, trend=False, mix=False):
    """Predict IR contrasts from optical contrasts, with no plug-in curve."""
    t, u = column(optical, 'mjd'), column(visits, 'mjd')
    ax = .16 if optical[0]['band'] == 'g' else .08
    ay = .16
    sx2 = column(optical, 'err')**2 + .03**2
    sy2 = (np.pi / 2) * column(visits, 'err' + ir[-1])**2 / column(visits, 'n') + floor**2
    x, a, dx = marginals(column(optical, 'raw' if raw else 'mag'), t, ax, sx2, trend, tau)
    y, b, dy = marginals(column(visits, ('raw' if raw else 'w') + ir[-1]), u, ay, sy2, trend, tau)
    delta = np.abs(u[None, :, None] - LAGS[:, None, None] - t)
    cross = rho * ax * ay * (dy @ np.exp(-delta / tau) @ dx.T)
    independent = b[None]
    if mix:
        # Normalised 50:50 direct and delayed signals. The correlated
        # component now has a lag-dependent autocovariance.
        norm2 = (2 + 2 * np.exp(-np.abs(LAGS) / tau))[:, None, None]
        cross = (cross + cross[ZERO]) / np.sqrt(norm2)
        du = np.subtract.outer(u, u)
        k = np.exp(-np.abs(du) / tau)
        shifted = np.exp(-np.abs(du + LAGS[:, None, None]) / tau)
        km = (2*k + shifted + shifted.transpose(0, 2, 1)) / norm2
        b = b + (rho*ay)**2 * (dy @ (km - k) @ dy.T)
    n = len(y)
    # Whiten the optical side of the cross-covariance; the last row is
    # the independent null distribution using the same two marginals.
    chol = np.linalg.cholesky(a)
    c = np.linalg.solve(chol, cross.reshape(-1, len(x)).T).T.reshape(-1, n, len(x))
    mean = c @ np.linalg.solve(chol, x)
    covariance = b - c @ c.transpose(0, 2, 1)
    return (y, np.vstack([mean, np.zeros(n)]), np.concatenate([covariance, independent]),
            (delta.min(axis=-1) <= 30).sum(axis=-1),
            np.sum((t.min() <= u - LAGS[:, None]) & (u - LAGS[:, None] <= t.max()), axis=1))


def log_ratios(mean, covariance):
    # Express each log density as a quadratic polynomial in IR contrasts.
    h = np.linalg.inv(covariance)
    linear = (h @ mean[:, :, None])[:, :, 0]
    constant = -.5 * (np.linalg.slogdet(covariance)[1] + (linear * mean).sum(axis=1))
    n = mean.shape[1]
    i, j = np.triu_indices(n)
    coeff = np.column_stack([constant, linear, -h[:, i, j] * np.where(i == j, .5, 1.)])
    coeff = coeff[:-1] - coeff[-1]

    def evaluate(samples):
        terms = np.column_stack([np.ones(len(samples)), samples, samples[:, i] * samples[:, j]])
        return terms @ coeff.T

    return evaluate


def rank(x, null):
    return (1 + np.count_nonzero(null >= x)) / (len(null) + 1)


def calibrated(key, seed, optical, visits, mix):
    y, mean, covariance, near, inside = model(optical, visits, key['ir'], mix=mix)
    score = log_ratios(mean, covariance)
    observed = score(y[None])[0]
    best = int(observed.argmax())
    rng = np.random.Generator(np.random.PCG64(seed))
    factors = np.linalg.cholesky(covariance)

    def inject(i):
        z = rng.standard_normal((DRAWS, len(y)))
        return score(mean[i] + z @ factors[i].T)

    independent = inject(-1).max(axis=1)
    zero = inject(ZERO)
    null = np.sort(zero.max(axis=1) - zero[:, ZERO])
    rows = []
    for i, lag in enumerate(LAGS):
        sims = zero if i == ZERO else inject(i)
        err = np.abs(LAGS[sims.argmax(axis=1)] - lag)
        loss = sims.max(axis=1) - sims[:, i]
        p = rank(observed[best] - observed[i], loss)
        # Independent calibration sample for power (at lag 0 use fresh draws).
        test = inject(i) if i == ZERO else sims
        improvement = test.max(axis=1) - test[:, ZERO]
        reject = 1 + DRAWS - np.searchsorted(null, improvement, side='left') <= ALPHA * (1 + DRAWS)
        rows.append(dict(**key, lag=lag, score=observed[i], p=p, hit=np.mean(err <= 30),
                         near=near[i], inside=inside[i], power=reject.mean(), alias=np.mean(err >= 180)))
    summary = dict(**key, best=LAGS[best], score=observed[best],
                   p_ind=rank(observed[best], independent), p_zero=rows[ZERO]['p'],
                   zero_alias=rows[ZERO]['alias'], n_optical=len(optical),
                   n_ir=len(visits), draws=DRAWS)
    return rows, summary


def sensitivity(key, optical, visits):
    # Diagnostics only. No selection of the most favourable simulation model.
    variants = {'short': dict(tau=100.), 'long': dict(tau=900.),
                'weak': dict(rho=.5), 'pure': dict(rho=1.),
                'noise': dict(floor=.08), 'raw': dict(raw=True), 'trend': dict(trend=True)}
    for label, settings in variants.items():
        y, m, c, _, _ = model(optical, visits, key['ir'], **settings)
        s = log_ratios(m, c)(y[None])[0]
        yield dict(**key, variant=label, best=LAGS[s.argmax()], score=s.max(), gain=s.max()-s[ZERO])
    # Delete one IR visit at a time by a linear projection of the base law.
    y, m, c, _, _ = model(optical, visits, key['ir'])
    for j, row in enumerate(visits):
        v = np.delete(np.vstack([np.zeros(len(y)), np.eye(len(y))]), j, axis=0)
        d = v[1:] - v[0]
        s = log_ratios(m @ d.T, d @ c @ d.T)((d @ y)[None])[0]
        yield dict(**key, variant='drop' + row['visit'], best=LAGS[s.argmax()],
                   score=s.max(), gain=s.max()-s[ZERO])


def main():
    ztf, wise = table('epochs-days'), table('infrared')
    scans, summaries, checks = [[], []], [[], []], []
    for name in NAMES:
        for optical in ('g', 'r'):
            x = [r for r in ztf if r['name'] == name and r['band'] == optical and r['mag']]
            t = column(x, 'mjd')
            y = [r for r in wise if r['name'] == name and t.min() <= float(r['mjd']) <= t.max()]
            assert [int(r['visit']) for r in y] == list(range(9, 22))
            for ir in ('W1', 'W2'):
                key = dict(name=name, optical=optical, ir=ir)
                for mix in (0, 1):
                    # Common random numbers for comparing response models.
                    rows, summary = calibrated(key, 39000 + len(summaries[mix]), x, y, mix)
                    print(mix, summary, flush=True)
                    summaries[mix].append(summary)
                    scans[mix].extend(rows)
                checks.extend(sensitivity(key, x, y))
    for mix, label in enumerate(('reverb', 'reverb-mix')):
        save(label, scans[mix])
        save(label + '-summary', summaries[mix])
    save('reverb-checks', checks)


if __name__ == '__main__':
    main()
