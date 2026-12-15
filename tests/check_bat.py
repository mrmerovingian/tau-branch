"""Offline checks for 3C 273, independent of analysis/bat.py. Python 3.10+."""
import csv
from bisect import bisect_left
from collections import Counter
from datetime import date, timedelta
from decimal import Decimal
from hashlib import sha256
from math import fsum, isclose, isfinite, sqrt
from pathlib import Path
from statistics import median


DATA = Path(__file__).resolve().parents[1] / 'data'


def read(name, checksum=None):
    path = DATA / (name + '.csv')
    if checksum:
        assert sha256(path.read_bytes().replace(b'\r\n', b'\n')).hexdigest() == checksum, name
    with path.open(encoding='utf-8', newline='') as stream:
        return list(csv.DictReader(stream))


def inputs():
    # Frozen TIME, RATE, ERROR, DATA_FLAG columns (1, 2, 3, 8) of the daily release.
    daily = read('bat-daily', 'a0e94f6c1547e6b011958c5b317f54a90b812e762727a3859b9f0e3e40f6941b')
    assert Counter(r['flag'] for r in daily) == {'0': 6385, '2': 19, '3': 162, '4': 6}
    days = [int(r['mjd']) for r in daily]
    assert days == sorted(set(days)) and (days[0], days[-1]) == (53416, 61332)
    bat = [(int(r['mjd']), float(r['rate']), float(r['error']))
           for r in daily if int(r['flag']) == 0]
    assert all(isfinite(y) and isfinite(e) and e > 0 for _, y, e in bat)
    assert sum(y < 0 for _, y, _ in bat) == 948  # No significance or positivity cut.
    ztf = read('dense-observed', '675327e0b9bf7e546c0bba23f8b108e87aef7fe97d946e4bd6f354452b84e96a')
    assert Counter(r['band'] for r in ztf) == {'g': 582, 'r': 608}
    assert len({r['expid'] for r in ztf}) == len(ztf)
    assert all(int(r['catflags']) == 0 and float(r['magerr']) > 0 for r in ztf)
    # Compare observer MJD to MJD, never heliocentric JD to MJD.
    optical = sorted((float(r['mjd']), r['band'], float(r['mag'])) for r in ztf)
    assert 58204 < optical[0][0] < 58205 and 60853 < optical[-1][0] < 60854
    return bat, optical


def windows(bat, optical, width, phase):
    """Search both sorted sequences at explicit half-open edges."""
    start = bat[0][0] - (bat[0][0] - phase) % width
    for day in range(start, bat[-1][0] + 1, width):
        lo, hi = (day,), (day + width,)
        points = bat[bisect_left(bat, lo):bisect_left(bat, hi)]
        if not points:
            continue
        # Scale all weights by the smallest variance in this window.
        scale = min(e for _, _, e in points)
        weights = [(scale / e)**2 for _, _, e in points]
        norm = fsum(weights)
        mean = fsum(w * p[1] for w, p in zip(weights, points)) / norm
        obs = optical[bisect_left(optical, lo):bisect_left(optical, hi)]
        brightness = {}
        for band in 'gr':
            mags = [mag for _, b, mag in obs if b == band]
            if len(mags) >= 3:
                brightness[band] = -median(mags)
        yield day, len(points), mean, scale / sqrt(norm), brightness


def pearson(rows, band):
    x = [row[2] for row in rows]
    y = [row[4][band] for row in rows]
    mx, my = fsum(x)/len(x), fsum(y)/len(y)
    dx = [v - mx for v in x]
    dy = [v - my for v in y]
    return fsum(a*b for a, b in zip(dx, dy)) / sqrt(fsum(a*a for a in dx)*fsum(b*b for b in dy))


def check_month(rows):
    tab = read('bat-month')
    assert len(tab) == len(rows) == 257
    for (day, n, rate, err, mag), r in zip(rows, tab):
        assert (int(r['start']), int(r['stop']), int(r['n'])) == (day, day+30, n)
        assert isclose(float(r['rate']), rate, rel_tol=1e-12, abs_tol=1e-18)
        assert isclose(float(r['error']), err, rel_tol=1e-12)
        for b in 'gr':
            value = r['neg_mag_'+b]
            assert (float(value) == mag[b]) if b in mag else (value == '')


def season(row):
    # The August boundary lies in the gap between ZTF observing seasons.
    mid = date(1858, 11, 17) + timedelta(days=row[0]+15)
    return mid.year + (mid.month >= 8)


def sensitivity(rows):
    good = [r for r in rows if r[1] >= 15]
    common = [r for r in good if len(r[4]) == 2]
    assert len(common) == 37 and max(map(season, common)) == 2024
    for band, n, base, joint, early in (
            ('g', 48, -.279446, .022741, .029707),
            ('r', 47, -.031360, .007443, .018752)):
        selected = [r for r in good if band in r[4]]
        assert len(selected) == n
        excluded = {s: pearson([r for r in selected if season(r) != s], band)
                    for s in range(2018, 2026)}
        for got, expected in [(pearson(selected, band), base), (pearson(common, band), joint),
                              (excluded[2025], early)]:
            assert abs(got - expected) < 5e-7
        print(f'30 d {band}: n={n}, r={base:+.6f}, common n=37 r={joint:+.6f}, '
              f'omit 2024/25 r={early:+.6f}, omit one season '
              f'[{min(excluded.values()):+.6f}, {max(excluded.values()):+.6f}]')


def check_offsets():
    bat, optical = inputs()
    table = read('bat-offsets')
    by_key = {(int(r['width']), int(r['offset']), r['band']): r for r in table}
    assert len(by_key) == len(table) == 210
    for width in (15, 30, 60):
        for phase in range(width):
            rows = list(windows(bat, optical, width, phase))
            assert sum(row[1] for row in rows) == len(bat)
            if (width, phase) == (30, 0):
                check_month(rows)
                sensitivity(rows)
            for band in 'gr':
                pairs = [r for r in rows if 2*r[1] >= width and band in r[4]]
                expected = by_key[width, phase, band]
                assert len(pairs) == int(expected['n'])
                assert abs(pearson(pairs, band) - float(expected['pearson'])) < 2e-13


def check_spectrum():
    # Türler et al. (1999), Tables 1 and 5 in Jy, Table 2 in mJy.
    # https://aas.aanda.org/articles/aas/pdf/1999/01/ds7889.pdf
    rows = read('spectrum', '061d9398863c5ca7250f14745369f64cf29f84b512538167a51430f704ca5693')
    assert [int(r['table']) for r in rows] == [1]*6 + [2]*8 + [5]*7
    mjy = {'100 μm': (2935.8, 636), '20 μm': (826.5, 286), '10 μm': (387.5, 134.8),
           'K': (83.8, 13.5), 'V': (28.6, 3.2), 'B': (26.5, 3.1),
           '3000 Å': (24.8, 6.5), '1700 Å': (16.2, 4)}
    sed = {}
    previous = 0
    for r in rows:
        nu, mean, sd = map(Decimal, (r['nu_hz'], r['mean_jy'], r['sd_jy']))
        assert nu > previous and mean > 0 and sd > 0
        previous = nu
        assert 1962 <= int(r['first']) <= int(r['last']) <= 1997 and int(r['n']) >= 2
        if r['table'] == '2':
            assert (mean*1000, sd*1000) == tuple(Decimal(str(x)) for x in mjy[r['band']])
        if r['table'] == '5':
            energy, unit = r['band'].split()
            ev = float(energy) * {'keV': 1e3, 'MeV': 1e6, 'GeV': 1e9}[unit]
            assert isclose(float(nu), ev * 1.602176634e-19 / 6.62607015e-34, rel_tol=.001)
        # νFν in erg s⁻¹ cm⁻². One Jy is 10⁻²⁶ W m⁻² Hz⁻¹.
        sed[r['band']] = nu * mean * Decimal('1e-26') * Decimal('1e7') / 10000
    assert sed['5 GHz'] == Decimal('1.92e-12')
    assert sed['V'] == Decimal('1.573e-10')
    assert max(sed.values()) == sed['1 MeV'] == Decimal('4.356e-10')


if __name__ == '__main__':
    check_offsets()
    check_spectrum()
    print('OK: 257 BAT bins, 210 phase/band statistics, 21 spectral measurements')
