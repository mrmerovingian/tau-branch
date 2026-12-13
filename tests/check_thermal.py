"""Numerical normalization, source transcription, blind controls and CSVs."""
import csv
import math
from pathlib import Path
from random import Random
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'analysis'))
import thermal as t


def bolometric():
    # Integrate nu F_nu d(ln nu) directly. Limits correspond to h nu/kT ~ 1e-5 to 80.
    for temp in (180, 300, 4500):
        step = math.log(80/1e-5) / 5000
        nu0 = 1e-5 * t.K * temp / t.H
        nu = (nu0 * math.exp((j+.5)*step) for j in range(5000))
        total = sum(f * t.flux(t.C*1e6/f, temp, 1) for f in nu) * step * 1e-29
        expected = 3.828e26 / (4*math.pi * (3.085677581491367e19)**2)
        assert math.isclose(total, expected, rel_tol=1e-10)
    assert math.isclose(t.flux(20.795, distance=1)/t.flux(20.795, distance=10), 100.)


def compare(name, computed):
    with (ROOT / 'data' / name).open(encoding='utf-8') as f:
        saved = list(csv.DictReader(f))
    assert len(saved) == len(computed)
    for row, data in zip(saved, computed):
        assert row.keys() == data.keys()
        for key, value in data.items():
            if isinstance(value, str):
                assert row[key] == value
            else:
                assert math.isclose(float(row[key]), value, rel_tol=6e-11, abs_tol=1e-15)


def photometry():
    rows = list(t.photometry())
    assert [r['dered_mJy'] for r in rows] == [.696, .584, .402, .377, .362]
    assert [r['stat_mJy'] for r in rows] == [.010]*5
    assert list(t.WAVE) == [12.810, 15.064, 17.984, 20.795, 25.365]
    tight = min(rows, key=lambda r: r['limit_Lsun'])
    assert tight['band'] == 'F2100W'
    assert math.isclose(tight['limit_Lsun'], (.377+.01*2.32634787404)/21.590636059)
    assert min(r['limit_Lsun'] for r in rows) < min(r['box_limit_Lsun'] for r in rows) < .0186
    assert .0197 < min(r['cal5_limit_Lsun'] for r in rows) < .0198
    compare('thermal.csv', rows)


def blind():
    # Same noise and background, different physical labels, identical measurements.
    for seed in range(20):
        candidate = t.mock(Random(seed), injected=1.)
        assert candidate == t.mock(Random(seed), dust300=1.)
        assert math.isclose(t.score(candidate)-t.score(t.mock(Random(seed))), 1.)
    rows = list(t.recovery())
    compare('thermal-injections.csv', rows)
    assert len(rows) == 7 and len({r['cut_Lsun'] for r in rows}) == 1
    assert all(0 <= r['wilson95_lo'] <= r['flag_rate'] <= r['wilson95_hi'] <= 1 for r in rows)
    assert .005 < rows[0]['flag_rate'] < .015
    assert rows[-2]['hits'] == rows[-1]['hits'] == 10000
    assert .097 < t.zero_limit(60, .5) < .098
    b = rows[0]['flag_rate']
    cap = t.zero_limit(60, 1., b)
    assert math.isclose((1 - b - cap*(1-b))**60, .05)


if __name__ == '__main__':
    bolometric()
    photometry()
    blind()
    print('thermal OK')
