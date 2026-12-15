"""Exact checks of the Steward wavelengths and the two-epoch tilt costs."""
import csv
import math
import re
import struct
import tarfile
from collections import defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations, product
from pathlib import Path

if __package__:
    from .check_continuum import PARTS
    from .check_tilt import UNIT, log
else:
    from check_continuum import PARTS
    from check_tilt import UNIT, log


DATA = Path(__file__).resolve().parents[1] / 'data'
WINDOWS = {
    mask: [tuple(tuple(map(int, piece.split('-'))) for piece in band.split())
           for band in PARTS[mask]]
    for mask in ('raw', 'both', 'shift_both')
}
PARTITIONS = tuple(combinations(range(5), 3))
STEP = Q(1, 10**6)  # percentage points


def read(name):
    with (DATA / (name + '.csv')).open() as stream:
        return list(csv.DictReader(stream))


def pixels(blob):
    cards = {}
    for pos in range(0, len(blob), 80):
        card = blob[pos:pos+80].decode('ascii')
        if card[:8].strip() == 'END':
            break
        if card[8:10] == '= ':
            cards[card[:8].strip()] = card[10:].split('/')[0].strip().strip("'").strip()
    else:
        raise AssertionError('Missing FITS END')
    start = ((pos + 80 + 2879) // 2880) * 2880
    assert cards['OBJECT'] == '3C273' and cards['NAXIS'] == '1' and cards['BITPIX'] == '-32'
    assert Q(cards.get('BSCALE', '1')) == 1 and Q(cards.get('BZERO', '0')) == 0
    n = int(cards['NAXIS1'])
    samples = struct.unpack_from(f'>{n}f', blob, start)
    return cards, samples


def moments(h, values):
    # Use integer coordinates for pixel edges and an independent common
    # dyadic unit for the stored binary32 intensities.
    step = Q(h['CD1_1'])
    centre = Q(h['CRVAL1']) + (1 - Q(h['CRPIX1'])) * step
    assert step == Q(h['CDELT1']) and step > 0
    scale = 2 * math.lcm(centre.denominator, step.denominator)
    dx, left = int(step * scale), int((centre - step/2) * scale)
    assert left <= 5000 * scale and left + len(values) * dx >= 7000 * scale
    dyadic = [v.as_integer_ratio() for v in values]
    unit = max(d for _, d in dyadic)
    weights = [p * (unit // d) for p, d in dyadic]
    for mask, bands in WINDOWS.items():
        means, fluxes = [], []
        for pieces in bands:
            mass = first = 0
            for lo, hi in pieces:
                a, b = lo * scale, hi * scale
                for j in range((a-left)//dx, (b-1-left)//dx + 1):
                    lower = max(a, left + j*dx)
                    upper = min(b, left + (j+1)*dx)
                    # Raw bands cover every pixel overlapping [5000,7000].
                    assert lower < upper and weights[j] >= 0, (h['DATE-OBS'], h['UT'], j)
                    m = weights[j] * (upper-lower)
                    mass += m
                    first += m * (upper+lower)
            assert mass > 0
            means.append(Q(first, 2 * scale * mass))
            fluxes.append(Q(mass * 10**12, unit * scale))
        yield mask, means, fluxes


def spectra(standards):
    # Match by exposure timestamp rather than the order inside the tar files.
    ids = {(r['date'], r['fits_ut']): int(r['idx']) for r in standards}
    assert len(ids) == len(standards) == len(set(ids.values())) == 298
    dates = {day[2:].replace('-', '') for day, _ in ids}
    means, flux = {}, {}
    for path in (DATA / 'steward').glob('3c273*.tar.gz'):
        with tarfile.open(path) as archive:
            for member in archive:
                name = Path(member.name).name
                match = re.fullmatch(r'3c273(?:_\d+)?\.fc\.spec_(\d{6})\.fits', name)
                if not member.isfile() or not match or match[1] not in dates:
                    continue
                h, values = pixels(archive.extractfile(member).read())
                idx = ids.pop((h['DATE-OBS'], h['UT']))
                for mask, x, intensity in moments(h, values):
                    means[mask, idx], flux[mask, idx] = x, intensity
    assert not ids and len(means) == len(flux) == 894
    for table, prefix, expected in [('wavelength', 'x', means), ('continuum', 'I', flux)]:
        missing = set(expected)
        for row in read(table):
            key = row['mask'], int(row['idx'])
            if table == 'continuum' and key[0] not in WINDOWS:
                continue
            missing.remove(key)
            assert [Q(row[f'{prefix}{j}']) for j in range(1, 6)] == expected[key], key
        assert not missing
    return means, flux


def groups(standards):
    selected = defaultdict(set)
    for row in standards:
        if row['flag']:
            continue
        i = int(row['idx'])
        telescope = row['telescope']
        selected['clean'].add(i)
        selected[telescope].add(i)
        selected['run-{}-{}-{}'.format(row['run'], telescope, row['aperture'])].add(i)
        if int(row['cycle']) >= 3 and row['aperture'] == '5' and Q(row['airmass']) <= Q(3, 2):
            selected['slit'].add(i)
    assert len(selected['clean']) == 294 and len(selected['slit']) == 157
    return {key: ids for key, ids in selected.items() if len(ids) >= 3}


def limits(percent):
    return tuple(2 * z for z in log((100 + percent) / (100 - percent)))


def witness(row, ids, means, flux):
    mask = row['mask']
    budget = Q(row['lower'])
    assert 0 <= budget < 100 and (budget / STEP).denominator == 1
    slopes = [Q(x, 2000 * UNIT) for x in log(1 + Q(int(row['drift']), 100))]
    centres, costs = [], []
    for j, pieces in enumerate(WINDOWS[mask]):
        mus = [means[mask, i][j] for i in ids]
        centre = round((min(mus) + max(mus)) / 2, 3)
        assert isinstance(centre, Q)
        centres.append(centre)
        delta = max(abs(mu - centre) for mu in mus)
        radius = Q(pieces[-1][1] - pieces[0][0], 2)
        # Jensen bounds one side. The tilted variance is at most radius²
        # on the other. Each gap compares two epochs, in log units of 1/UNIT.
        costs.append([UNIT * (2*b*delta + (b*radius)**2/2) for b in slopes])

    @lru_cache(None)
    def gap(i, j, bands):
        a, b, c = bands
        assert bands in PARTITIONS
        w = (centres[c]-centres[b]) / (centres[c]-centres[a])
        assert 0 < w < 1
        ratio = [log(flux[mask, j][k] / flux[mask, i][k]) for k in bands]
        return tuple(w * (ratio[0][s] - costs[a][1-s])
                     + (1-w) * (ratio[2][s] - costs[c][1-s])
                     - ratio[1][1-s] - costs[b][1-s] for s in (0, 1))

    next_level = limits(budget + STEP)[0]
    if not budget:
        assert not row['epochs'] and not row['bands']
        # These small groups admit exhaustive verification: every triple has
        # at least one possible middle epoch lacking a positive rounded bound.
        assert len(ids) <= 5
        for triple in combinations(ids, 3):
            assert any(all(any(gap(i, j, abc)[1] < next_level for j in triple if j != i)
                           for abc in PARTITIONS) for i in triple), (row, triple)
        return False

    epochs = list(map(int, row['epochs'].split()))
    projections = [tuple(int(k)-1 for k in word) for word in row['bands'].split()]
    assert len(epochs) == len(set(epochs)) == len(projections) == 3 and set(epochs) <= ids
    gaps = [gap(i, j, abc) for i, abc in zip(epochs, projections) for j in epochs if i != j]
    assert len(gaps) == 6 and min(lo for lo, _ in gaps) > limits(budget)[1], row
    # Check the reported rounding for this triple, without assuming optimality.
    assert min(hi for _, hi in gaps) < next_level, row
    return True


def main():
    standards = read('standards')
    means, flux = spectra(standards)
    samples = groups(standards)
    missing = set(product(WINDOWS, samples, ('5', '10', '20')))
    assert len(missing) == 486
    positive = 0
    for row in read('moments'):
        missing.remove((row['mask'], row['sample'], row['drift']))
        positive += witness(row, samples[row['sample']], means, flux)
    assert not missing and positive == 345
    print('OK: 298 FITS, 4470 exact first moments, 486 rows,',
          positive * 6, 'strict comparisons, 141 zero rows checked exhaustively')


if __name__ == '__main__':
    main()
