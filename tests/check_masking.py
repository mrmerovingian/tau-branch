"""Verify all 30 five-band bounds over the rationals, without either solver."""
import csv
from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path


DATA = Path(__file__).resolve().parents[1] / 'data'
STEP = F(1, 10**9)  # percentage points


def read(name):
    with (DATA/(name+'.csv')).open() as f:
        return list(csv.DictReader(f))


def ratio(pp):
    return ((100+pp)/(100-pp))**2


def verify_support(rows, bands, k, t, rho):
    """Exhibit opposite supporting slopes for max(b) - rho min(b)."""
    assert 0 <= t <= 1 and rho >= 1 and k in bands
    i, j = (b for b in bands if b != k)
    lines = []
    for row in rows.values():
        a, b, d = row[i], row[j], row[k]
        lines.append(((a+t*(b-a))/d, (b-a)/d))
    lo = min(x for x, _ in lines)
    hi = max(x for x, _ in lines)
    assert lo > 0 and rho*lo == hi
    top = [m for x, m in lines if x == hi]
    bottom = [m for x, m in lines if x == lo]
    if t > 0:
        assert min(top) <= rho*max(bottom)
    if t < 1:
        assert max(top) >= rho*min(bottom)
    return rho


def verify_case(report, rows, proofs):
    lower, upper = F(report['lower']), F(report['upper'])
    assert 0 < lower < upper < 100 and int(report['n']) == len(rows)
    assert len(proofs) == 30 + 5 + len(rows)
    scores = {}
    for triplet in combinations('12345', 3):
        bands = ''.join(triplet)
        scores[bands] = min(verify_support(rows, bands, k, *proofs['support', bands, k])
                            for k in bands)
    best = max(scores.values())
    assert scores[report['bands']] == best
    assert ratio(lower) < best <= ratio(lower+STEP)
    worst = F(0)
    for idx, row in rows.items():
        a, b = proofs['epoch', '', idx]
        for j, obs in row.items():
            x, y = proofs['band', '', j]
            assert obs > 0 and min(a, b, x, y) >= 0
            worst = max(worst, abs(a*x + b*y - obs)/obs)
    assert upper-STEP <= 100*worst < upper and lower < 100*worst
    return upper-lower


def main():
    source = read('stokes-flux')
    groups = {
        'all': {r['idx'] for r in source},
        'slit': {r['idx'] for r in source if r['aperture'] == '5'
                 and int(r['cycle']) >= 3 and F(r['airmass']) <= F(3, 2)},
        'march': {r['idx'] for r in source if '2010-03-15' <= r['date'] <= '2010-03-21'},
    }
    assert list(map(len, groups.values())) == [298, 159, 13]
    flux, certs = defaultdict(dict), defaultdict(dict)
    for r in read('continuum'):
        block = flux[r['mask']]
        assert r['idx'] not in block
        block[r['idx']] = {j: F(r['I'+j]) for j in '12345'}
    assert len(flux) == 10 and all(table.keys() == groups['all'] for table in flux.values())
    for r in read('masking-proof'):
        block = certs[r['mask'], r['sample']]
        point = r['kind'], r['bands'], r['idx']
        assert point not in block
        block[point] = F(r['first']), F(r['second'])
    assert certs.keys() == {(a, b) for a in flux for b in groups}
    assert sum(map(len, certs.values())) == 5750
    gaps = []
    for r in read('masking'):
        key = r['mask'], r['sample']
        rows = {i: flux[key[0]][i] for i in groups[key[1]]}
        gaps.append(verify_case(r, rows, certs.pop(key)))
    assert not certs and len(gaps) == 30
    print('OK: 900 support minima, 23500 products, 30 strictly outward intervals,',
          gaps.count(STEP), 'of width 1e-9 percentage points')


if __name__ == '__main__':
    main()
