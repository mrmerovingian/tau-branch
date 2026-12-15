"""Independent checks of the published windows. Optional --from-dir verifies raw FITS."""
import argparse
import csv
import re
import struct
import tarfile
from collections import Counter, defaultdict
from datetime import datetime
from math import fsum, hypot, isclose, sqrt
from pathlib import Path
from statistics import median


DATA = Path(__file__).resolve().parents[1] / 'data'
WINDOWS = ((5000, 5500), (5500, 5800), (5800, 6200), (6200, 6500), (6500, 7000), (5000, 7000))


def read(name):
    with (DATA / name).open(encoding='utf-8', newline='') as stream:
        return list(csv.DictReader(stream))


def check_windows(summary):
    records = read('stokes-spectra.csv')
    assert len(records) == 2322 and len(summary) == 389
    assert len({r['date'] for r in records}) == 377
    blocks = defaultdict(list)
    for r in records:
        i = int(r['idx'])
        blocks[i].append(r)
        assert (r['date'], r['ut']) == (summary[i]['date'], summary[i]['ut'])
    assert set(blocks) == set(range(389)) - {137, 352}
    counts = Counter(int(summary[i]['cycle']) for i in blocks)
    assert [counts[i] for i in range(1, 11)] == [31, 61, 51, 41, 35, 35, 35, 33, 36, 29]
    for rows in blocks.values():
        assert tuple((int(r['lo']), int(r['hi'])) for r in rows) == WINDOWS
        assert [int(r['n']) for r in rows] == [125, 75, 100, 75, 125, 500]
        for comp in 'qu':
            values = [float(r[comp]) for r in rows]
            std = [float(r['rms_'+comp]) for r in rows]
            assert all(abs(v) <= 1 for v in values) and all(0 < s < 1 for s in std)
            assert min(values[:-1]) <= values[-1] <= max(values[:-1])
            # The total sum of squares includes within-window and between-window terms.
            assert 499*std[-1]**2 >= fsum((int(r['n'])-1)*s*s for r, s in zip(rows[:-1], std[:-1]))
    assert (float(blocks[55][-1]['q']), float(blocks[55][-1]['u'])) == (
        -0.001401759625878185, 0.015819440595805645)
    assert (float(blocks[305][-1]['q']), float(blocks[305][-1]['u'])) == (
        0.00012359749598545022, 0.0012445288011804223)
    march = [i for i in blocks if '2010-03-15' <= summary[i]['date'] <= '2010-03-21']
    assert march == list(range(55, 68))
    for ids, q, u, maximum, idx in [
            (blocks, .00015990427849441762, .00017296486333012555, .005379629713481438, 184),
            (march, .00017656963829696184, .0000857024815529581, .0003531517010674625, 66)]:
        delta = {i: [abs(float(blocks[i][-1][c])-float(summary[i][c])) for c in 'qu'] for i in ids}
        for j, target in enumerate((q, u)):
            assert isclose(median(d[j] for d in delta.values()), target, rel_tol=1e-13)
        distance, key = max((hypot(*d), i) for i, d in delta.items())
        assert key == idx and isclose(distance, maximum, rel_tol=1e-13)
    return blocks


def decode(raw):
    # Here the primary data are read from the last two 2880-byte records.
    cards = [raw[p:p+80].decode('ascii') for p in range(0, len(raw)-5760, 80)]
    header = {s[:8].strip(): s[10:].split('/')[0].strip().strip("'").strip()
              for s in cards if s[8:10] == '= '}
    n = int(header['NAXIS1'])
    assert 887 <= n <= 1064 and header['BITPIX'] == '-32'
    y = struct.unpack_from('>'+str(n)+'f', raw, len(raw)-5760)
    d = float(header['CD1_1'])
    start = float(header['CRVAL1']) + d*(1-float(header['CRPIX1']))
    return header, [(start + d*k, value) for k, value in enumerate(y)]


def check_raw(folder, blocks):
    files = defaultdict(dict)
    for path in sorted(folder.glob('3c273*.tar.gz')):
        with tarfile.open(path) as archive:
            for item in archive:
                match = re.fullmatch(r'3c273(?:_(\d+))?\.([qu])_(\d{6})\.fits', Path(item.name).name)
                if match and item.isfile():
                    order, comp, code = match.groups()
                    day = datetime.strptime(code, '%y%m%d').date().isoformat()
                    files[day, int(order or 1)][comp] = decode(archive.extractfile(item).read())
    assert len(files) == 388
    for comp in 'qu':
        files['2016-02-16', 1][comp] = decode((folder / f'16feb16.{comp}.fits').read_bytes())
    assert {h['OBJECT'] for h, _ in files.pop(('2017-05-24', 1)).values()} == {'3C279'}
    assert sorted(h['UT'] for h, _ in files.pop(('2011-06-01', 1)).values()) == ['5:06:45.00', '5:12:06.00']
    # Match by chronological filename order, independently of the main UT rule.
    for (day, order), rows in zip(sorted(files), blocks.values(), strict=True):
        assert day == rows[0]['date']
        for c in 'qu':
            h, pixels = files[day, order][c]
            assert h['OBJECT'] == '3C273' and h['DATE-OBS'] == day
            for r, (lo, hi) in zip(rows, WINDOWS):
                v = sorted(y for x, y in pixels if lo <= x < hi)
                n = len(v)
                assert n == int(r['n'])
                assert (v[(n-1)//2]+v[n//2])/2 == float(r[c])
                mean = fsum(v)/n
                sd = sqrt(fsum((x-mean)**2 for x in v)/(n-1))
                assert isclose(sd, float(r['rms_'+c]), rel_tol=1e-14)
    print('OK: independently decoded all accepted FITS pairs')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--from-dir', type=Path)
    args = parser.parse_args()
    selected = [r for r in read('stokes-observed.csv') if r['band'] == '5000-7000']
    blocks = check_windows(selected)
    print('OK: 387 pairs, 2322 spectral windows, 13 March pairs')
    if args.from_dir:
        check_raw(args.from_dir, blocks)
