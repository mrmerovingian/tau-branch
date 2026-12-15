"""Independent rank diagnostics from Steward flux-calibrated spectra of 3C 273."""
import csv
import re
import sys
import tarfile
from decimal import Decimal as D, localcontext
from fractions import Fraction as F
from io import BytesIO
from itertools import combinations
from pathlib import Path

sys.dont_write_bytecode = True
import stokes_spectra as archive


DIR = archive.DATA / 'steward'
OUTPUT = archive.DATA / 'stokes-flux.csv'
FIELDS = 'idx cycle date ut aperture airmass same_grid I1 I2 I3 I4 I5'.split()


def integrate(header, values):
    """Integrate piecewise-constant pixel cells over fixed windows in Å."""
    with localcontext() as context:
        context.prec = 140
        step = D(header['CDELT1'])
        x = D(header['CRVAL1']) + (D('0.5')-D(header['CRPIX1'])) * step
        totals, widths = [D(0)]*5, [D(0)]*5
        for value in values:
            if x < 7000 and x+step > 5000:
                z = D.from_float(value)
                assert z.is_finite() and z > 0
                for j, (lo, hi) in enumerate(archive.BANDS[:5]):
                    length = min(x+step, hi) - max(x, lo)
                    if length > 0:
                        totals[j] += length*z
                        widths[j] += length
            x += step
        assert widths == [500, 300, 400, 300, 500]
        return tuple(str((v*10**12).normalize()) for v in totals)


def load():
    with (archive.DATA/'stokes-observed.csv').open() as stream:
        summary = [r for r in csv.DictReader(stream) if r['band'] == '5000-7000']
    pairs = archive.spectra(DIR)
    accepted = archive.match_pairs(pairs, summary)
    lookup = {id(pair): i for i, pair in accepted.items()}
    result = {}
    found = 0
    for cycle, digest in enumerate(archive.ARCHIVES, 1):
        name = '3c273' + ('' if cycle == 1 else f'_{cycle}') + '.tar.gz'
        raw = archive.source(DIR, 'Objects/'+name, name, digest)
        with tarfile.open(fileobj=BytesIO(raw), mode='r:gz') as tar:
            for member in tar:
                match = re.fullmatch(r'(3c273(?:_\d+)?)\.fc\.spec_(\d{6})\.fits', Path(member.name).name)
                if not match or not member.isfile():
                    continue
                found += 1
                h, wl, values = archive.spectrum(tar.extractfile(member).read())
                day = h['DATE-OBS']
                assert day[2:].replace('-', '') == match[2]
                pair = pairs.get((cycle, day, match[1]))
                if id(pair) not in lookup:
                    continue
                i = lookup[id(pair)]
                q, u = pair['q'][0], pair['u'][0]
                assert h['BUNIT'] == 'erg/cm2/s/A' and h['OBJECT'] == '3C273'
                assert h['APERTURE'] == q['APERTURE'] == u['APERTURE']
                assert h['UT'] in (q['UT'], u['UT'])
                assert D(h['EXPTIME']) == D(q['EXPTIME']) + D(u['EXPTIME'])
                same = int(wl == pair['q'][1] == pair['u'][1])
                assert i not in result
                result[i] = [i, cycle, day, summary[i]['ut'], h['APERTURE'],
                             h['AIRMASS'], same, *integrate(h, values)]
    assert found == 301 and len(result) == 298
    return [result[i] for i in sorted(result)]


def ratio(matrix):
    """Exact minimum spread R. Relative radius is (sqrt(R)-1)/(sqrt(R)+1)."""
    assert len(matrix) == 3 and all(len(row) == 3 and min(row) > 0 for row in matrix)
    bounds = []
    for k in range(3):
        i, j = (c for c in range(3) if c != k)
        b = [F(row[i], row[k]) for row in matrix]
        s = [F(row[j], row[k]) for row in matrix]
        candidates = [b, s]  # t = 0 and t = infinity, up to a common multiplier
        for r, p in combinations(range(3), 2):
            if s[r] != s[p]:
                t = (b[p]-b[r])/(s[r]-s[p])
                if t > 0:
                    candidates.append([x+t*y for x, y in zip(b, s)])
        for v in candidates:
            bounds.append(max(v)/min(v))
    return min(bounds)


def relative_error(spread):
    # Both the positive combination and the opposite column can change.
    with localcontext() as ctx:
        ctx.prec = 50
        root = (D(spread.numerator) / D(spread.denominator)).sqrt()
        return (root-1) / (root+1)


def diagnose(rows):
    values = {r[0]: list(map(F, r[-5:])) for r in rows}

    def test(ids, cols):
        return ratio([[values[i][j] for j in cols] for i in ids])

    def report(label, ids, cols):
        error = relative_error(test(ids, cols))
        print(label, ids, 'bands', tuple(j+1 for j in cols), f'{100*error:.9f}%')

    report('March, first/middle/last', (55, 61, 67), (0, 1, 4))
    report('March, selected', (55, 59, 66), (0, 1, 2))
    report('March, same slit', (55, 56, 59), (0, 1, 3))
    # Exploratory colour extremes in a matched-aperture, low-airmass subset.
    pool = [r[0] for r in rows if r[1] >= 3 and r[4] == '5' and D(r[5]) <= D('1.5')]
    assert len(pool) == 159
    for _ in range(4):
        extremes = {fn(pool, key=lambda i: values[i][b]/values[i][a])
                    for a, b in combinations(range(4), 2) for fn in (min, max)}
        _, ids, cols = max((test(ids, cols), ids, cols) for ids in combinations(sorted(extremes), 3)
                           for cols in combinations(range(4), 3))
        report('Disjoint', ids, cols)
        pool = [i for i in pool if i not in ids]


if __name__ == '__main__':
    data = load()
    diagnose(data)
    with OUTPUT.open('w', newline='') as out:
        writer = csv.writer(out, lineterminator='\n')
        writer.writerow(FIELDS)
        writer.writerows(data)
