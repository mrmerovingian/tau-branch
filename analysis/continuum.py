"""3C 273. Exact masked integrals of the 298 matched Steward flux spectra."""
import csv
import re
import sys
import tarfile
from decimal import Decimal as D, Inexact, localcontext
from io import BytesIO
from pathlib import Path

sys.dont_write_bytecode = True
if __package__:
    from . import stokes_spectra as fits
else:
    import stokes_spectra as fits


DATA = fits.DATA
ROOT = DATA / 'steward'
BASE = (5000, 5500, 5800, 6200, 6500, 7000)
SHIFT = (5000, 5300, 5600, 6100, 6500, 7000)
AIR = ((6250, 6340), (6840, 7000))
AGN = ((5000, 5110), (5180, 5460), (5540, 5850), (5950, 6220), (6740, 6870))
CUTS = {'raw': (), 'air': AIR, 'agn': AGN, 'both': AGN + AIR}
CASES = {prefix + key: (limits, cuts)
         for prefix, limits in [('', BASE), ('shift_', SHIFT)] for key, cuts in CUTS.items()}
CASES.update(hb=(BASE, (AGN[2],)), o2b=(BASE, (AIR[1],)))
FIELDS = ['I1', 'I2', 'I3', 'I4', 'I5']


def windows(edges, cuts):
    """Disjoint pieces of each observed-frame band after subtracting a union."""
    result = []
    for a, b in zip(edges, edges[1:]):
        knots = sorted({a, b} | {x for cut in cuts for x in cut if a < x < b})
        pieces = [(lo, hi) for lo, hi in zip(knots, knots[1:])
                  if not any(l <= lo < h for l, h in cuts)]
        assert pieces
        result.append(pieces)
    return result


def areas(h, pixels, knots):
    """Primitive of the pixel-cell model. Exact for the stored floats and decimal WCS."""
    step = D(h['CDELT1'])
    edge = D(h['CRVAL1']) + (D('0.5') - D(h['CRPIX1']))*step
    j, running, primitive = 0, D(0), {}
    for x in knots:
        while edge+step <= x:
            running += step * D.from_float(pixels[j])
            edge += step
            j += 1
        assert edge <= x < edge+step
        primitive[x] = running + (x-edge) * D.from_float(pixels[j])
    return primitive


def selected():
    with (DATA/'stokes-flux.csv').open() as stream:
        rows = list(csv.DictReader(stream))
    with (DATA/'stokes-observed.csv').open() as stream:
        spec = [r for r in csv.DictReader(stream) if r['band'] == '5000-7000']
    order, requested = {}, {}
    indexed = {int(r['idx']): r for r in rows}
    for i, entry in enumerate(spec):
        day = entry['date']
        order[day] = order.get(day, 0) + 1
        if i in indexed:
            row = indexed[i]
            assert row['date'] == day and row['ut'] == entry['ut']
            requested[int(row['cycle']), day, order[day]] = row
    assert len(rows) == len(indexed) == len(requested) == 298
    for cycle, digest in enumerate(fits.ARCHIVES, 1):
        name = '3c273' + ('' if cycle == 1 else f'_{cycle}') + '.tar.gz'
        raw = fits.source(ROOT, 'Objects/'+name, name, digest)
        with tarfile.open(fileobj=BytesIO(raw), mode='r:gz') as tar:
            for member in tar:
                m = re.fullmatch(r'3c273(?:_(\d+))?\.fc\.spec_(\d{6})\.fits', Path(member.name).name)
                if not m or not member.isfile():
                    continue
                h, _, y = fits.spectrum(tar.extractfile(member).read())
                key = cycle, h['DATE-OBS'], int(m[1] or 1)
                if key in requested:
                    assert h['OBJECT'] == '3C273' and h['BUNIT'] == 'erg/cm2/s/A'
                    assert key[1][2:].replace('-', '') == m[2]
                    yield requested.pop(key), h, y
    assert not requested


def calculate():
    cases = {name: windows(*case) for name, case in CASES.items()}
    knots = sorted({x for bands in cases.values() for band in bands for seg in band for x in seg})
    output = {key: {} for key in cases}
    with localcontext() as ctx:
        ctx.prec = 150
        ctx.traps[Inexact] = True
        for row, h, y in selected():
            area = areas(h, y, knots)
            i = int(row['idx'])
            for name, bands in cases.items():
                total = tuple(sum(area[b]-area[a] for a, b in band)*10**12 for band in bands)
                assert min(total) > 0
                if name == 'raw':
                    assert total == tuple(D(row[field]) for field in FIELDS)
                output[name][i] = tuple(str(x.normalize()) for x in total)
    return cases, output


if __name__ == '__main__':
    windows_by_mask, values = calculate()
    with (DATA/'continuum.csv').open('w', newline='') as out:
        writer = csv.writer(out, lineterminator='\n')
        writer.writerow(['mask', 'idx', *FIELDS])
        for mask, blocks in windows_by_mask.items():
            print(mask, len(values[mask]), [sum(b-a for a,b in band) for band in blocks])
            for idx, flux in sorted(values[mask].items()):
                writer.writerow([mask, idx, *flux])
