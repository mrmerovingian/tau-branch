"""Rebuild the 3C 273 Stokes windows from Steward FITS. Offline unless --fetch."""
import argparse
import csv
import re
import struct
import tarfile
from collections import Counter, defaultdict
from datetime import datetime
from decimal import Decimal, localcontext
from hashlib import sha256
from io import BytesIO, StringIO
from math import hypot, isfinite
from pathlib import Path
from statistics import median
from subprocess import check_output


ROOT = 'https://james.as.arizona.edu/~psmith/Fermi/DATA/'
DATA = Path(__file__).resolve().parents[1] / 'data'
OUTPUT = DATA / 'stokes-spectra.csv'
DIGEST = '767a5547e23b504f039a464e300aebdcec654aeb4b3a3d554dc34b2935e4d216'
FIELDS = 'idx date ut lo hi n q u rms_q rms_u'.split()
BANDS = ((5000, 5500), (5500, 5800), (5800, 6200), (6200, 6500), (6500, 7000), (5000, 7000))
ARCHIVES = (
    'a05e32c125bbf626a7b4d2dffc4029feb4b498e6de08ce0011c7214edefaded8',
    '9c560711402ee5375e04151d1f89c7df6cf43c05293cf1cacee34c668d015f78',
    '22c4e8a19b7e3c20b0d36cf26f3d522d359d43b6ca87fc8268d0d9c6c963b987',
    'ef1b8c1b0433932bfc96d622c31930ba9b96880b5cc351b395165b2243919113',
    '8d52be3a3bb41f249867a953a929f6ee365bbf9d02ca8ce61296707d98e3dea5',
    '15f81fdb0fbdf925145907330ffab8b29d5d4cb02284b4eafae27dffb9974a12',
    '9685f23f02d4a79728c48a8af7524de48f309e28272b19309e138b0fcc20874f',
    '94856903a8319e04c2cf6c78481b024255f5fcd8eb527430c90f70d73323acae',
    '44821f0cb9b903b39887905250cdc7e1f30082f37c4954b0f948c09c0c6a5b54',
    'b7688fe7c09f42d63b66acf24b0ca2712a00c2877e1d5e6c0f7a196cfa994186',
)
EXTRA = {'q': '24c9ad107b460d47ae7de9ac0faf5d25a43c68c24841e9732433ef6364919977',
         'u': 'b585f7684ad60cbf39d816ebac297811a59b8edc730c84da4430291f8627e9fa'}


def source(folder, path, filename, digest):
    raw = ((folder / filename).read_bytes() if folder else
           check_output(['curl', '--silent', '--show-error', '--fail', '--location',
                         '--max-time', '90', '--retry', '1', ROOT + path]))
    if sha256(raw).hexdigest() != digest:
        raise ValueError(f'Steward file changed, check before processing: {path}')
    return raw


def spectrum(raw):
    """Only the single-HDU, linear, unscaled IRAF spectra of this release."""
    h = {}
    for pos in range(0, len(raw), 80):
        card = raw[pos:pos+80].decode('ascii')
        if card[:8] == 'END     ':
            break
        if card[8:10] == '= ':
            text = card[10:].strip()
            h[card[:8].strip()] = (text.split("'")[1] if text.startswith("'")
                                  else text.split('/')[0]).strip()
    else:
        raise ValueError('Missing FITS END')
    required = {'SIMPLE': 'T', 'BITPIX': '-32', 'NAXIS': '1',
                'CTYPE1': 'LINEAR', 'DC-FLAG': '0'}
    if (any(h[k] != v for k, v in required.items()) or 'BZERO' in h or 'BSCALE' in h
            or h.get('EXTEND', 'F') != 'F'
            or 'units=angstroms' not in h['WAT1_001'].lower()):
        raise ValueError('Unexpected FITS layout')
    start = (pos//2880 + 1)*2880
    n = int(h['NAXIS1'])
    inc = float(h['CDELT1'])
    if not (3.99 < inc < 4.01 and inc == float(h['CD1_1'])
            and len(raw) == start + ((4*n + 2879)//2880)*2880):
        raise ValueError('Invalid dispersion, data size or additional HDU')
    values = struct.unpack_from(f'>{n}f', raw, start)
    ref, refpixel = float(h['CRVAL1']), float(h['CRPIX1'])
    wavelength = tuple(ref + (i-refpixel)*inc for i in range(1, n+1))
    return h, wavelength, values


def spectra(folder):
    pairs = defaultdict(dict)
    for cycle, digest in enumerate(ARCHIVES, 1):
        name = '3c273' + ('' if cycle == 1 else f'_{cycle}') + '.tar.gz'
        raw = source(folder, 'Objects/'+name, name, digest)
        with tarfile.open(fileobj=BytesIO(raw), mode='r:gz') as tar:
            for item in tar:
                match = re.fullmatch(r'(3c273(?:_\d+)?)\.([qu])_(\d{6})\.fits', Path(item.name).name)
                if not match:
                    continue
                base, comp, day = match.groups()
                day = datetime.strptime(day, '%y%m%d').date().isoformat()
                pair = pairs[cycle, day, base]
                if comp in pair or not item.isfile():
                    raise ValueError(item.name)
                pair[comp] = spectrum(tar.extractfile(item).read())
    # The two FITS files are linked individually, but absent from the cycle 8 tar.
    if len(pairs) != 388 or (8, '2016-02-16', '3c273') in pairs:
        raise ValueError('Unexpected seasonal coverage')
    for comp, digest in EXTRA.items():
        raw = source(folder, f'Date/16feb16/data/3c273.{comp}.fits', f'16feb16.{comp}.fits', digest)
        pairs[8, '2016-02-16', '3c273'][comp] = spectrum(raw)
    return pairs


def seconds(text):
    h, m, s = map(float, text.split(':'))
    return 3600*h + 60*m + s


def match_pairs(pairs, summary):
    accepted = {}
    for (cycle, day, base), pair in sorted(pairs.items()):
        q, u = pair['q'][0], pair['u'][0]
        if q['DATE-OBS'] != day or u['DATE-OBS'] != day or q['APERTURE'] != u['APERTURE']:
            raise ValueError((day, base))
        if q['OBJECT'] != '3C273' or u['OBJECT'] != '3C273':
            print('Rejected object', day, q['OBJECT'], u['OBJECT'])
            continue
        lo, hi = sorted(seconds(h['UT']) for h in (q, u))
        match = [i for i, row in enumerate(summary) if row['date'] == day
                 and int(row['cycle']) == cycle and lo <= seconds(row['ut']) <= hi]
        if not match:
            print('Rejected time', day, q['UT'], u['UT'])
            continue
        if len(match) != 1 or match[0] in accepted:
            raise ValueError(f'Ambiguous observation on {day}')
        accepted[match[0]] = pair
    if set(accepted) != set(range(389)) - {137, 352}:
        raise ValueError('Unexpected set of matches')
    return accepted


def scatter(values):
    """Sample SD. Integer moments avoid loss of precision for dyadic FITS values."""
    ratios = [v.as_integer_ratio() for v in values]
    base = max(d for _, d in ratios)
    x = [a*(base//d) for a, d in ratios]
    n = len(x)
    with localcontext() as ctx:
        ctx.prec = 60
        var = Decimal(n*sum(j*j for j in x) - sum(x)**2) / (n*(n-1))
        return float(var.sqrt()/base)


def windows(pairs, summary):
    for i, pair in sorted(pairs.items()):
        row = summary[i]
        for lo, hi in BANDS:
            n = (hi-lo)//4
            samples = []
            for comp in 'qu':
                _, wavelengths, values = pair[comp]
                vals = [x for w, x in zip(wavelengths, values) if lo <= w < hi]
                if len(vals) != n or not all(isfinite(x) and abs(x) <= 1 for x in vals):
                    raise ValueError((i, comp, lo, hi))
                samples.append(vals)
            q, u = samples
            yield (i, row['date'], row['ut'], lo, hi, n,
                   median(q), median(u), scatter(q), scatter(u))


def check(table, summary):
    if sha256(table).hexdigest() != DIGEST:
        raise ValueError('Windowed data changed')
    rows = list(csv.DictReader(StringIO(table.decode('ascii'))))
    counts = Counter()
    full = []
    for r in rows:
        i, lo, hi = map(int, (r['idx'], r['lo'], r['hi']))
        counts[i, lo, hi] += 1
        if (r['date'], r['ut'], int(r['n'])) != (summary[i]['date'], summary[i]['ut'], (hi-lo)//4):
            raise ValueError(f'Bad index or wavelength count at {i}')
        if (lo, hi) == (5000, 7000):
            full.append((i, *(float(r[k])-float(summary[i][k]) for k in 'qu')))
    if counts != {(i, lo, hi): 1 for i in range(389) if i not in (137, 352) for lo, hi in BANDS}:
        raise ValueError('Unexpected window coverage')
    for label, group in [('all', full), ('March', [p for p in full if 55 <= p[0] <= 67])]:
        print(label, len(group), 'median |Δq|, |Δu|',
              *(median(abs(t[j]) for t in group) for j in (1, 2)),
              'max (distance, index)', max((hypot(q, u), i) for i, q, u in group))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument('--fetch', action='store_true', help='Read Steward archives sequentially')
    mode.add_argument('--from-dir', type=Path, help='Use local archives plus 16feb16.{q,u}.fits')
    args = parser.parse_args()
    with (DATA/'stokes-observed.csv').open(encoding='utf-8') as stream:
        summary = [r for r in csv.DictReader(stream) if r['band'] == '5000-7000']
    if len(summary) != 389:
        raise ValueError('Check the parent selection with stokes_observed.py')
    if not args.fetch and not args.from_dir:
        check(OUTPUT.read_bytes().replace(b'\r\n', b'\n'), summary)
        return
    accepted = match_pairs(spectra(args.from_dir), summary)
    out = StringIO()
    writer = csv.writer(out, lineterminator='\n')
    writer.writerow(FIELDS)
    writer.writerows(windows(accepted, summary))
    table = out.getvalue().encode('ascii')
    check(table, summary)
    if OUTPUT.exists():
        if OUTPUT.read_bytes().replace(b'\r\n', b'\n') != table:
            raise ValueError('Refusing to overwrite a different local file')
    else:
        OUTPUT.write_bytes(table)


if __name__ == '__main__':
    main()
