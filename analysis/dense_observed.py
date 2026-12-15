"""Две открытые кривые блеска ZTF DR24 для 3C 273. Сеть только с --fetch."""
from argparse import ArgumentParser
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
import csv
from hashlib import sha256
from io import StringIO
from math import isfinite
from pathlib import Path
from statistics import median
from subprocess import check_output


OUTPUT = Path(__file__).resolve().parents[1] / 'data' / 'dense-observed.csv'
SHA256 = '675327e0b9bf7e546c0bba23f8b108e87aef7fe97d946e4bd6f354452b84e96a'
SOURCE = ('https://irsa.ipac.caltech.edu/cgi-bin/ZTF/nph_light_curves?'
          'ID={}&FORMAT=CSV&COLLECTION=ztf_dr24')
# Идентификатор и nobsrel из публичной таблицы ztf_objects_dr24.
OBJECTS = {'g': ('473101200004287', 667), 'r': ('473201200005489', 698)}
FIELDS = ('mjd', 'band', 'mag', 'magerr', 'catflags', 'oid', 'hjd', 'exptime',
          'expid', 'chi', 'sharp', 'airmass', 'magzp', 'magzprms', 'clrcoeff',
          'clrcounc', 'programid', 'ra', 'dec')


def fetch(band):
    oid, size = OBJECTS[band]
    raw = check_output(['curl', '--fail', '--silent', '--show-error', '--location',
                        '--max-time', '300', '--retry', '2', SOURCE.format(oid)])
    rows = list(csv.DictReader(StringIO(raw.decode('ascii'))))
    if len(rows) != size:
        raise ValueError(f'{band}: получено {len(rows)} вместо {size} экспозиций')
    selected = []
    for row in rows:
        if (row['oid'] != oid or row['filtercode'] != 'z'+band or
                tuple(int(row[k], 0) for k in ('field','ccdid','qid')) != (473, 1, 2)):
            raise ValueError('Не совпадает идентификатор объекта, фильтр или детектор')
        row['band'] = band
        if usable(row):
            selected.append({key: row[key] for key in FIELDS})
    print(band, 'catflags', sorted(Counter(r['catflags'] for r in rows).items()),
          'принято', len(selected), flush=True)
    return selected


def usable(row):
    return (int(row['catflags']) == 0 and float(row['magerr']) > 0 and
            all(isfinite(float(row[k])) for k in ('mjd','hjd','mag','magerr','exptime'))
            and float(row['exptime']) > 0)


def encode(rows):
    out = StringIO()
    writer = csv.DictWriter(out, fieldnames=FIELDS, lineterminator='\n')
    writer.writeheader()
    writer.writerows(rows)
    return out.getvalue().encode('ascii')


def order(row):
    return float(row['mjd']), row['band'], int(row['expid'])


def check(rows):
    if Counter(r['band'] for r in rows) != {'g': 582, 'r': 608}:
        raise ValueError('Число измерений не совпадает с ngoodobsrel DR24')
    if rows != sorted(rows, key=order) or len({r['expid'] for r in rows}) != len(rows):
        raise ValueError('Нарушен порядок экспозиций или повторяется expid')
    for row in rows:
        if tuple(row) != FIELDS or not usable(row) or row['oid'] != OBJECTS[row['band']][0]:
            raise ValueError('Ошибка схемы, отбора или идентификации полосы')
        # Допуск покрывает время прохождения света от Солнца до Земли.
        mid = float(row['mjd']) + float(row['exptime']) / 172800
        if abs(float(row['hjd']) - 2400000.5 - mid) > 0.006:
            raise ValueError('Неверно сопоставлены гелиоцентрическое время и MJD')


def describe(rows):
    times = {}
    for band in OBJECTS:
        group = [row for row in rows if row['band'] == band]
        t = times[band] = [float(r['hjd']) - 2400000.5 for r in group]
        print(band, len(t), 'HMJD', round(t[0], 6), round(t[-1], 6),
              'медиана интервала', round(median(b-a for a,b in zip(t,t[1:])), 5),
              'медиана magerr', round(median(float(r['magerr']) for r in group), 6),
              'экспозиции, с', dict(Counter(r['exptime'] for r in group)),
              'mag ≤ 13,2', sum(float(r['mag']) <= 13.2 for r in group))
    for first, second in ('gr','rg'):
        for lo, hi in ((10,15),(27,28)):
            # Все упорядоченные пары. Повторное использование одной экспозиции допустимо.
            n = sum(lo <= b-a <= hi for a in times[first] for b in times[second])
            print(first+'→'+second, f'[{lo}, {hi}] сут.', n)


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--fetch', action='store_true', help='запросить DR24 через curl')
    args = parser.parse_args()
    if args.fetch:
        with ThreadPoolExecutor(max_workers=2) as pool:
            rows = sorted((r for group in pool.map(fetch, OBJECTS) for r in group), key=order)
        table = encode(rows)
    else:
        table = OUTPUT.read_bytes()
        rows = list(csv.DictReader(StringIO(table.decode('ascii'))))
    check(rows)
    if sha256(table).hexdigest() != SHA256:
        raise ValueError('Таблица отличается от зафиксированной выборки DR24')
    if args.fetch:
        if OUTPUT.exists() and OUTPUT.read_bytes() != table:
            raise ValueError('Локальная таблица изменена. Перезапись отменена')
        if not OUTPUT.exists():
            OUTPUT.write_bytes(table)
    print(len(rows), SHA256)
    describe(rows)


if __name__ == '__main__':
    main()
