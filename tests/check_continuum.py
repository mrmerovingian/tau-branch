"""Independently verify all 14900 integrals by exact integer pixel overlaps."""
import csv
import math
import re
import struct
import tarfile
from collections import defaultdict
from fractions import Fraction as F
from pathlib import Path


DATA = Path(__file__).resolve().parents[1] / 'data'
RAW = ['5000-5500', '5500-5800', '5800-6200', '6200-6500', '6500-7000']
ALT = ['5000-5300', '5300-5600', '5600-6100', '6100-6500', '6500-7000']
AGN = ['5110-5180 5460-5500', '5500-5540', '5850-5950', '6220-6500', '6500-6740 6870-7000']
BOTH = AGN[:3] + ['6220-6250 6340-6500', '6500-6740']
SPLIT = ['5110-5180', '5460-5540']
PARTS = {
    'raw': RAW, 'shift_raw': ALT,
    'air': RAW[:3]+['6200-6250 6340-6500', '6500-6840'],
    'shift_air': ALT[:3]+['6100-6250 6340-6500', '6500-6840'],
    'agn': AGN, 'shift_agn': SPLIT+AGN[2:],
    'both': BOTH, 'shift_both': SPLIT+BOTH[2:],
    'hb': [RAW[0], '5500-5540', '5850-6200']+RAW[3:],
    'o2b': RAW[:4]+['6500-6840'],
}


def flux(row):
    return [F(row[f'I{j}']) for j in range(1, 6)]


def full_rank(matrix):
    # Fraction-free elimination on a 5 x 5 minor of each sample.
    a = []
    for row in matrix:
        unit = math.lcm(*(x.denominator for x in row))
        a.append([int(unit*x) for x in row])
    for j in range(5):
        assert a[j][j] != 0
        for i in range(j+1, 5):
            a[i] = [v*a[j][j] - w*a[i][j] for v,w in zip(a[i], a[j])]


def check_file(blob, recorded):
    cards = [blob[i:i+80].decode('ascii') for i in range(0, len(blob)-5760, 80)]
    h = {s[:8].strip(): s[10:].split('/')[0].strip().strip("'").strip()
         for s in cards if s[8:10] == '= '}
    assert h['OBJECT'] == '3C273' and h['BITPIX'] == '-32'
    n = int(h['NAXIS1'])
    values = struct.unpack_from('>'+str(n)+'f', blob, len(blob)-5760)
    dyadic = [v.as_integer_ratio() for v in values]
    unit = max(d for _, d in dyadic)
    y = [a*(unit//d) for a,d in dyadic]
    step = F(h['CD1_1'])
    x0 = F(h['CRVAL1'])+(F(1,2)-F(h['CRPIX1']))*step
    scale = math.lcm(step.denominator, x0.denominator)
    first, dx = int(x0*scale), int(step*scale)
    areas = {}
    for key in {k for windows in PARTS.values() for group in windows for k in group.split()}:
        lo, hi = [int(s)*scale for s in key.split('-')]
        left, right = (lo-first)//dx, (hi-1-first)//dx
        assert 0 <= left <= right < n
        total = 0
        for j in range(left, right+1):
            length = min(hi, first+(j+1)*dx)-max(lo, first+j*dx)
            total += length*y[j]
        areas[key] = F(total*10**12, scale*unit)
    for mask, windows in PARTS.items():
        expected = [sum(areas[p] for p in group.split()) for group in windows]
        assert recorded[mask] == expected and min(expected) > 0


def main():
    with (DATA/'stokes-flux.csv').open() as src:
        rows = {int(r['idx']):r for r in csv.DictReader(src)}
    values = defaultdict(dict)
    with (DATA/'continuum.csv').open() as src:
        for r in csv.DictReader(src):
            idx = int(r['idx'])
            assert r['mask'] not in values[idx]
            values[idx][r['mask']] = flux(r)
    assert len(rows) == 298 and rows.keys() == values.keys()
    for i, blocks in values.items():
        assert blocks.keys() == PARTS.keys() and blocks['raw'] == flux(rows[i])
        for key in ('raw', 'air', 'agn', 'both'):
            assert sum(blocks[key]) == sum(blocks['shift_'+key])
    for group in [list(rows), [i for i in rows if 55 <= i <= 67],
                  [i for i,r in rows.items() if int(r['cycle']) >= 3 and r['aperture'] == '5'
                   and F(r['airmass']) <= F(3,2)]]:
        for key in PARTS:
            full_rank([values[i][key] for i in sorted(group)[:5]])
    dates = defaultdict(list)
    for i in sorted(rows):
        dates[rows[i]['date'][2:].replace('-', '')].append(i)
    files = defaultdict(list)
    for path in (DATA/'steward').glob('3c273*.tar.gz'):
        with tarfile.open(path) as tar:
            for member in tar:
                m = re.fullmatch(r'3c273(?:_(\d+))?\.fc\.spec_(\d{6})\.fits', Path(member.name).name)
                if m and member.isfile() and m[2] in dates:
                    files[m[2]].append((int(m[1] or 1), tar.extractfile(member).read()))
    assert files.keys() == dates.keys()
    for day, ids in dates.items():
        for idx, (_, payload) in zip(ids, sorted(files[day]), strict=True):
            check_file(payload, values[idx])
    print('OK: 2980 rows, 14900 exact integrals, 30 nonzero five-band minors')


if __name__ == '__main__':
    main()
