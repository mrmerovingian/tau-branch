"""Steward Observatory 3C 273 polarimetry, Fermi cycles 1–10. Network only with --fetch."""
import argparse
import csv
from collections import Counter
from datetime import datetime
from decimal import Decimal
from hashlib import sha256
from html.parser import HTMLParser
from io import StringIO
from math import atan2, degrees, hypot, isclose, isfinite, sqrt
from pathlib import Path
from statistics import median
from subprocess import check_output


OUTPUT = Path(__file__).resolve().parents[1] / 'data' / 'stokes-observed.csv'
ROOT = 'https://james.as.arizona.edu/~psmith/Fermi/DATA/Objects/'
SIZES = (38, 61, 52, 41, 35, 35, 35, 33, 37, 29)
FIELDS = ('mjd', 'cycle', 'date', 'ut', 'jd', 'band', 'q', 'u', 'rms_q', 'rms_u',
          'p_pct', 'p_err_pct', 'evpa_deg', 'evpa_err_deg', 'p_limit', 'evpa_weak')
DIGEST = '516c2da0c220f766038a5bba07c089b38ab3ca7dd3f64ebd8dbf1594c36be65d'


class Sheet(HTMLParser):
    """OpenOffice HTML preserves unrounded numeric cells in SDVAL."""
    def __init__(self):
        super().__init__()
        self.rows = []
        self.cell = None

    def handle_starttag(self, name, attrs):
        if name == 'tr':
            self.rows.append([])
        if name == 'td':
            self.cell = ['', dict(attrs).get('sdval')]
            self.rows[-1].append(self.cell)

    def handle_data(self, data):
        if self.cell is not None:
            self.cell[0] += data.strip()

    def handle_endtag(self, name):
        if name == 'td':
            self.cell = None


def url(cycle):
    return ROOT + '3c273_pol' + ('' if cycle == 1 else f'_{cycle}') + '.html'


def diagnostics(row):
    q, u, rq, ru, p, dp, angle, da = (float(row[k]) for k in FIELDS[6:14])
    if not (all(map(isfinite, (q, u, rq, ru, p, dp, angle, da)))
            and 0 < hypot(q, u) <= 1 and min(rq, ru, p, dp, da) > 0
            and 0 <= angle < 180 and da <= 180):
        raise ValueError(f"Invalid polarimetry at {row['jd']}")
    # Numerical identities of this release, not calibrated errors of the median.
    divisor = {'5000-7000': sqrt(500), 'V': 1.0}[row['band']]
    rms = 50 * (rq + ru) / divisor
    residual = 10000 * (q*q + u*u) - rms*rms
    expected = (sqrt(residual) if residual > 0 else 2*rms,
                100 * max(rq, ru) / divisor, degrees(atan2(u, q))/2 % 180)
    if not all(isclose(a, b, abs_tol=1e-10, rel_tol=1e-12)
               for a, b in zip((p, dp, angle), expected)):
        raise ValueError(f"Check Stokes conventions at {row['jd']}")
    return str(int(residual <= 0)), str(int(p <= 3*dp))


def parse(cycle, raw):
    sheet = Sheet()
    sheet.feed(raw.decode('utf-8'))
    sheet.close()
    if [c[0] for c in sheet.rows[1][:13]] != [f'({i})' for i in range(1, 14)]:
        raise ValueError(f'Unexpected header in cycle {cycle}')
    count = 0
    for cells in sheet.rows[2:]:
        if not any(c[0] for c in cells):
            continue
        if cells[0][0] != '3C 273' or len(cells) < 13:
            raise ValueError(f'Unexpected row in cycle {cycle}')
        # Recover the displayed cells as an independent check of SDVAL precision.
        for i, places in [(3, 5)] + list(enumerate((4, 4, 4, 4, 2, 2, 1, 1), 5)):
            text, number = cells[i]
            if abs(Decimal(text) - Decimal(number)) > Decimal('0.5').scaleb(-places):
                raise ValueError(f'Displayed and stored values disagree at {cells[3][0]}')
        jd = cells[3][1]
        mjd = str(Decimal(jd) - Decimal('2400000.5'))
        numbers = [cells[i][1] for i in (5, 7, 6, 8, 9, 10, 11, 12)]
        values = [mjd, str(cycle), cells[1][0], cells[2][0], jd, cells[4][0], *numbers]
        row = dict(zip(FIELDS[:14], values, strict=True))
        row['p_limit'], row['evpa_weak'] = diagnostics(row)
        yield row
        count += 1
    if count != SIZES[cycle-1]:
        raise ValueError(f'Unexpected sample size in cycle {cycle}')


def encode(rows):
    stream = StringIO()
    writer = csv.DictWriter(stream, fieldnames=FIELDS, lineterminator='\n')
    writer.writeheader()
    writer.writerows(rows)
    return stream.getvalue().encode('ascii')


def check(rows):
    if Counter(int(r['cycle']) for r in rows) != dict(enumerate(SIZES, 1)):
        raise ValueError('Cycle counts have changed')
    if Counter(r['band'] for r in rows) != {'V': 7, '5000-7000': 389}:
        raise ValueError('Unexpected wavelength coverage')
    last = 0
    for r in rows:
        time = datetime.fromisoformat(r['date'] + 'T' + r['ut'])
        mjd = Decimal(r['mjd'])
        delta = (time - datetime(1858, 11, 17)).total_seconds() - 86400*float(mjd)
        if not (abs(delta) < .001 and last < mjd == Decimal(r['jd']) - Decimal('2400000.5')):
            raise ValueError(f"Invalid date or order at {r['jd']}")
        last = mjd
        if diagnostics(r) != (r['p_limit'], r['evpa_weak']):
            raise ValueError(f"Inconsistent derived flags at {r['jd']}")
    if (sum(int(r['p_limit']) for r in rows), sum(int(r['evpa_weak']) for r in rows)) != (5, 46):
        raise ValueError('Derived flag counts have changed')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    source = parser.add_mutually_exclusive_group()
    source.add_argument('--fetch', action='store_true', help='Read the ten public summary pages')
    source.add_argument('--from-dir', type=Path, help='Read saved cycle1.html … cycle10.html')
    args = parser.parse_args()
    if args.fetch or args.from_dir:
        rows = []
        for cycle in range(1, 11):
            raw = ((args.from_dir / f'cycle{cycle}.html').read_bytes() if args.from_dir else
                   check_output(['curl', '--fail', '--silent', '--show-error', '--location',
                                 '--retry', '2', '--max-time', '60', url(cycle)]))
            rows.extend(parse(cycle, raw))
        table = encode(rows)
    else:
        table = OUTPUT.read_bytes().replace(b'\r\n', b'\n')
        rows = list(csv.DictReader(StringIO(table.decode('ascii'))))
    check(rows)
    if sha256(table).hexdigest() != DIGEST:
        raise ValueError('Archive or selection changed. Check the data before updating the digest.')
    if args.fetch or args.from_dir:
        if OUTPUT.exists() and OUTPUT.read_bytes().replace(b'\r\n', b'\n') != table:
            raise ValueError('Refusing to overwrite a different local table')
        if not OUTPUT.exists():
            OUTPUT.write_bytes(table)
    print(len(rows), rows[0]['date'], rows[-1]['date'], DIGEST)
    for band in ('5000-7000', 'V'):
        group = [r for r in rows if r['band'] == band]
        print(band, 'n', len(group), 'dates', len({r['date'] for r in group}),
              'median P (%)', median(float(r['p_pct']) for r in group),
              'weak', sum(int(r['evpa_weak']) for r in group))


if __name__ == '__main__':
    main()
