"""Проверка REML по полной матрице ковариации без импорта модели."""
import csv
from math import exp, fsum, isclose, isfinite, log, sqrt
from operator import mul
from pathlib import Path

try:
    from math import sumprod as dot
except ImportError:  # Python < 3.12
    def dot(x, y):
        return fsum(map(mul, x, y))


DATA = Path(__file__).resolve().parents[1] / 'data'
LAGS = (-14, 0, 10.5, 14, 28)
GRID = {k / 2 for k in range(-80, 81)}


def rows(name):
    with (DATA / name).open(encoding='ascii', newline='') as stream:
        yield from csv.DictReader(stream)


def seasons():
    observed = sorted((float(r['hjd']) - 2400000.5, r['band'],
                       float(r['mag']) - 13, float(r['magerr']))
                      for r in rows('dense-observed.csv'))
    result = []
    for point in observed:
        if not result or point[0] - result[-1][-1][0] > 100:
            result.append([])
        result[-1].append(point)
    assert [len(s) for s in result] == [71, 140, 162, 263, 178, 173, 157, 46]
    assert [sum(p[1] == 'g' for p in s) for s in result] == [29, 65, 78, 118, 67, 82, 109, 34]
    return result


def cholesky(matrix):
    """A = L Lᵀ. В памяти достаточно нижних треугольников."""
    lower = []
    for i, row in enumerate(matrix):
        line = []
        for j, previous in enumerate(lower):
            line.append((row[j] - dot(line[:j], previous[:j])) / previous[j])
        diagonal = row[i] - dot(line, line)
        assert diagonal > 0, (i, diagonal)
        line.append(sqrt(diagonal))
        lower.append(line)
    logdet = 2 * fsum(log(line[-1]) for line in lower)
    return lower, logdet


def whiten(lower, vector):
    """Решение L z = v."""
    z = []
    for row, value in zip(lower, vector):
        z.append((value - dot(row[:-1], z)) / row[-1])
    return z


def fit(design, response):
    """МНК после умножения наблюдений и столбцов плана на L⁻¹."""
    normal = [[dot(column, other) for other in design[:j+1]]
              for j, column in enumerate(design)]
    factor, logdet = cholesky(normal)
    beta = whiten(factor, [dot(column, response) for column in design])
    for j in reversed(range(len(beta))):
        beta[j] = (beta[j] - fsum(factor[k][j] * beta[k]
                                  for k in range(j+1, len(beta)))) / factor[j][j]
    residual = [y - dot(x, beta) for y, x in zip(response, zip(*design))]
    assert max(abs(dot(x, residual)) for x in design) < 1e-8
    return logdet, dot(residual, residual)


def dense(sample, lag):
    """При lag=None полосы порождены независимыми процессами."""
    times, bands, values, sigma = zip(*sample)
    # Моменты наблюдений остаются на местах, сдвигается только аргумент ядра.
    s = [t - lag if lag is not None and b == 'r' else t for t, b in zip(times, bands)]
    covariance = []
    for i, (u, err) in enumerate(zip(s, sigma)):
        row = [.04**2 * exp(-abs(u - v) / 40) if lag is not None or bands[i] == bands[j]
               else 0.0 for j, v in enumerate(s[:i])]
        covariance.append(row + [.04**2 + err**2 + .015**2])
    lower, log_cov = cholesky(covariance)
    design = []
    for band in ('g', 'r'):
        mask = [float(b == band) for b in bands]
        time = [m * (t - times[0]) / 100 for m, t in zip(mask, times)]
        design.extend((whiten(lower, mask), whiten(lower, time)))
    response = whiten(lower, values)
    log_normal, rss = fit(design, response)
    return -.5 * (log_cov + log_normal + rss), rss


def expected(samples):
    baseline = [dense(s, None)[0] for s in samples]
    for lag in LAGS:
        full = [dense(s, lag) for s in samples]
        for index, (score, chi2) in enumerate(full, 1):
            yield (index, lag), (score, chi2, baseline[index-1])
        yield (0, lag), (fsum(v[0] for v in full), fsum(v[1] for v in full), fsum(baseline))


def injections():
    """Проверка структуры и свойств максимумов в опубликованных опытах."""
    inputs = ('independent', '0', '10.422', '13.896', '27.792')
    trials = {}
    for row in rows('lag-injections.csv'):
        key = row['input'], int(row['trial'])
        assert key not in trials, ('повтор опыта', key)
        best, delta, gain, chi2 = (float(row[field]) for field in
                                  ('best', 'delta', 'above_zero', 'chi2'))
        assert best in GRID and all(map(isfinite, (delta, gain, chi2))), key
        # Ноль присутствует в сетке. Выигрыш равен нулю при выборе нуля.
        # В отличие от него разность с независимыми полосами может быть отрицательной.
        assert gain >= 0 and (best != 0 or gain == 0) and chi2 > 0, key
        trials[key] = best, delta, gain, chi2
    assert set(trials) == {(label, n) for label in inputs for n in range(1, 257)}
    assert len(set(trials.values())) == len(trials)
    recovered = [sum(abs(trials[label, n][0]-float(label)) <= 1 for n in range(1, 257))
                 for label in inputs[1:]]
    print(f'{len(trials)} опытов, восстановлены с точностью до суток {recovered} из 256')


def main():
    samples = seasons()
    sizes = [sum(map(len, samples)), *map(len, samples)]
    actual = {}
    for row in rows('lag.csv'):
        if row['model'] != 'base':
            continue
        season, lag = int(row['season']), float(row['lag'])
        assert (season, lag) not in actual, ('дублирование', season, lag)
        assert int(row['n']) == sizes[season], (season, lag, row['n'])
        actual[season, lag] = row
    assert set(actual) == {(i, lag) for i in range(9) for lag in GRID}
    for lag in GRID:
        for field in ('score', 'chi2', 'independent', 'delta'):
            total = fsum(float(actual[i, lag][field]) for i in range(1, 9))
            assert abs(total - float(actual[0, lag][field])) < 1e-7, (lag, field)
        for i in range(9):
            row = actual[i, lag]
            assert row['independent'] == actual[i, 0]['independent']
            assert abs(float(row['score']) - float(row['independent']) - float(row['delta'])) < 1e-7

    maximum = 0.0
    for key, (score, chi2, independent) in expected(samples):
        fields = {'score': score, 'chi2': chi2, 'independent': independent,
                  'delta': score-independent}
        for column, reference in fields.items():
            value = float(actual[key][column])
            assert isclose(value, reference, abs_tol=1e-7, rel_tol=0), (key, column, value, reference)
            maximum = max(maximum, abs(value-reference))
    print(f'REML, Холецкий и GLS — 8 сезонов и сумма, {len(LAGS)} задержек, '
          f'максимальная погрешность {maximum:.3g}')
    injections()


if __name__ == '__main__':
    main()
