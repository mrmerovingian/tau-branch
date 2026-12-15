"""Check archival pixel integrals exactly, then bracket rank thresholds by all 512 corners."""
import csv
import re
import struct
import tarfile
from collections import defaultdict
from fractions import Fraction as F
from itertools import product
from math import lcm
from pathlib import Path


DATA = Path(__file__).resolve().parents[1] / 'data'
EDGES = (5000, 5500, 5800, 6200, 6500, 7000)


def integral(raw):
    # Compute cumulative areas at all six edges in common integer units.
    cards = [raw[i:i+80].decode('ascii') for i in range(0, len(raw)-5760, 80)]
    h = {c[:8].strip(): c[10:].split('/')[0].strip().strip("'").strip()
         for c in cards if c[8:10] == '= '}
    assert h['OBJECT'] == '3C273' and h['BITPIX'] == '-32'
    n = int(h['NAXIS1'])
    y = struct.unpack_from(f'>{n}f', raw, len(raw)-5760)
    ratios = [x.as_integer_ratio() for x in y]
    denom = max(d for a, d in ratios)
    scaled = [a*(denom//d) for a, d in ratios]
    step = F(h['CD1_1'])
    left = F(h['CRVAL1']) + (F(1, 2)-F(h['CRPIX1']))*step
    cumulative = []
    for edge in EDGES:
        k, rem = divmod(edge-left, step)
        assert 0 < k < n
        cumulative.append((step*sum(scaled[:k])+rem*scaled[k])*10**12/denom)
    return tuple(b-a for a, b in zip(cumulative, cumulative[1:]))


def verify_input(rows):
    ordering = defaultdict(list)
    with (DATA/'stokes-observed.csv').open() as src:
        spec = [r for r in csv.DictReader(src) if r['band'] == '5000-7000']
    for i, row in enumerate(spec):
        ordering[row['date'][2:].replace('-', '')].append(i)
    seen = set()
    for path in (DATA/'steward').glob('3c273*.tar.gz'):
        with tarfile.open(path) as pack:
            for member in pack:
                m = re.fullmatch(r'3c273(?:_(\d+))?\.fc\.spec_(\d{6})\.fits', Path(member.name).name)
                if not m or m[2] in ('090324', '100706', '170524'):
                    continue
                i = ordering[m[2]][int(m[1] or 1)-1]
                assert i not in seen
                seen.add(i)
                assert rows[i]['date'] == spec[i]['date'] and rows[i]['ut'] == spec[i]['ut']
                expected = tuple(F(rows[i][f'I{j}']) for j in range(1, 6))
                assert integral(pack.extractfile(member).read()) == expected
    assert seen == set(rows)


def regular(matrix, deviation):
    # The determinant is affine in each entry separately. The entire closed
    # box is regular iff its vertices have a strict common determinant sign.
    low, high = 10**11-deviation, 10**11+deviation
    sign = None
    for vertex in product((low, high), repeat=9):
        a,b,c,d,e,f,g,h,i = (x*y for x,y in zip(matrix, vertex))
        det = a*(e*i-f*h)-b*(d*i-f*g)+c*(d*h-e*g)
        if not det or (sign is not None and sign != (det > 0)):
            return False
        sign = det > 0
    return True


def main():
    with (DATA/'stokes-flux.csv').open() as f:
        records = list(csv.DictReader(f))
    rows = {int(r['idx']): r for r in records}
    assert len(rows) == len(records) == 298 and sum(int(r['same_grid']) for r in records) == 166
    assert set(range(55, 68)) <= rows.keys()
    verify_input(rows)
    pool = {i for i, r in rows.items() if int(r['cycle']) >= 3
            and r['aperture'] == '5' and F(r['airmass']) <= F(3, 2)}
    assert len(pool) == 159
    seen = set()
    for dates, cols, units in [
        ((129, 287, 365), '124', 1936722393), ((131, 205, 366), '124', 1818903108),
        ((169, 229, 266), '124', 1454749145), ((175, 237, 261), '124', 1367518742),
        ((55, 61, 67), '125', 125591157), ((55, 59, 66), '123', 307278787),
        ((55, 56, 59), '124', 203012085),
    ]:
        if min(dates) > 67:
            assert set(dates) <= pool and seen.isdisjoint(dates)
            seen.update(dates)
        a = [F(rows[i]['I'+c]) for i in dates for c in cols]
        scale = lcm(*(x.denominator for x in a))
        integers = [int(x*scale) for x in a]
        assert regular(integers, units-1) and not regular(integers, units+1), dates
    print('OK: 1490 exact integrals, seven independently bracketed thresholds')


if __name__ == '__main__':
    main()
