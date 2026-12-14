"""Экспозиции NEOWISE у 3C 273. Обычный запуск проверяет локальную таблицу."""
from argparse import ArgumentParser
from collections import Counter
import csv
from hashlib import sha256
from http.client import IncompleteRead
from io import StringIO
from math import cos, fsum, hypot, isfinite, radians, sqrt
from pathlib import Path
from statistics import median
import sys
from time import sleep
from urllib.request import urlopen


OUTPUT = Path(__file__).resolve().parents[1]/'data'/'quasar-observed.csv'
URL = ('https://irsa.ipac.caltech.edu/cgi-bin/Gator/nph-query?catalog=neowiser_p1bs_psd'
       '&spatial=Cone&objstr=187.277915%20%2B2.052388&radius=2&radunits=arcsec&outfmt=1'
       '&selcols=mjd,ra,dec,w1mpro,w1sigmpro,w2mpro,w2sigmpro,cc_flags,qual_frame,'
       'qi_fact,moon_masked,ph_qual,saa_sep,satnum,scan_id,frame_num,w1rchi2,w2rchi2,w1sat,w2sat')
NAMES = {'mjd':'mjd', 'w1_mag':'w1mpro', 'w1_err':'w1sigmpro', 'w2_mag':'w2mpro',
         'w2_err':'w2sigmpro', 'ra_deg':'ra', 'dec_deg':'dec', 'scan_id':'scan_id',
         'frame_num':'frame_num'}
for field in ('cc_flags', 'qual_frame', 'qi_fact', 'moon_masked', 'ph_qual',
              'saa_sep', 'satnum', 'w1rchi2', 'w2rchi2'):
    NAMES[field] = field


def reasons(row):
    """Все причины исключения независимо друг от друга."""
    for field, required in (('cc_flags','0000'), ('satnum','0000'),
                            ('ph_qual','AA'), ('moon_masked','00')):
        if row[field] != required:
            yield field
    for field, good in (('qual_frame',lambda a: a == 10), ('qi_fact',lambda a: a == 1),
                        ('saa_sep',lambda a: a >= 5), ('w1_err',lambda a: a > 0),
                        ('w2_err',lambda a: a > 0), ('w1_mag',isfinite), ('w2_mag',isfinite)):
        try:
            value = float(row[field])
            if not isfinite(value) or not good(value):
                yield field
        except ValueError:
            yield field


def extract(ipac):
    """Разбор фиксированных полей IPAC в памяти, без промежуточных файлов."""
    header = next((line for line in ipac.splitlines() if line.startswith('|')), None)
    if not header:
        raise ValueError('Нет заголовка таблицы IPAC. '+ipac[:160])
    boundaries = [i for i, char in enumerate(header) if char == '|']
    columns = {header[a+1:b].strip(): slice(a+1,b)
               for a, b in zip(boundaries, boundaries[1:])}
    needed = set(NAMES.values()) | {'w1sat', 'w2sat'}
    if not needed <= set(columns):
        raise ValueError(f'Не найдены поля {needed-set(columns)}')
    accepted, excluded = [], Counter()
    for line in ipac.splitlines():
        if not line.strip() or line.startswith(('|', '\\')):
            continue
        row = {name: line[columns[key]].strip() for name, key in NAMES.items()}
        saturated = []
        for key in ('w1sat','w2sat'):
            try:
                if float(line[columns[key]]) == 0:
                    continue
            except ValueError:
                pass
            saturated.append(key)
        flags = tuple(reasons(row))+tuple(saturated)
        if flags:
            excluded[flags] += 1
        else:
            accepted.append(row)
    expected = next((int(line.split('=')[1]) for line in ipac.splitlines()
                     if line.startswith('\\RowsRetrieved')), None)
    if expected != len(accepted)+sum(excluded.values()):
        raise ValueError('Ответ IRSA неполон или изменился формат метаданных')
    accepted.sort(key=lambda r: (float(r['mjd']), r['scan_id'], int(r['frame_num'])))
    return accepted, excluded


def encode(rows):
    buffer = StringIO()
    writer = csv.DictWriter(buffer, fieldnames=NAMES.keys(), lineterminator='\n')
    writer.writeheader()
    writer.writerows(rows)
    return buffer.getvalue().encode('ascii')


def diagnostics(rows, limit=None):
    """Ошибки с общей компонентой возможны. Корреляция остатков только описательна."""
    groups = []
    for row in rows:
        if limit and max(float(row[k]) for k in ('w1rchi2','w2rchi2')) >= limit:
            continue
        if not groups or float(row['mjd'])-float(groups[-1][-1]['mjd']) > 10:
            groups.append([])
        groups[-1].append(row)
    spans = [float(v[-1]['mjd'])-float(v[0]['mjd']) for v in groups]
    gaps = [float(v[0]['mjd'])-float(u[-1]['mjd']) for u,v in zip(groups,groups[1:])]
    def residuals(key):
        out = []
        for visit in groups:
            series = [float(row[key]) for row in visit]
            middle = median(series)
            out.extend(x-middle for x in series)
        mean = fsum(out)/len(out)
        return [x-mean for x in out]
    x, y = residuals('w1_mag'), residuals('w2_mag')
    corr = fsum(a*b for a,b in zip(x,y))/sqrt(fsum(a*a for a in x)*fsum(b*b for b in y))
    print('Порог χ², кадров, групп, размах до, разрыв от, корреляция остатков',
          limit, len(x), len(groups), round(max(spans),8), round(min(gaps),8), round(corr,5))


def report(rows):
    if not rows or any(tuple(reasons(r)) for r in rows):
        raise ValueError('Не пройдена проверка качества')
    if len({(r['scan_id'], r['frame_num']) for r in rows}) != len(rows):
        raise ValueError('В кадре несколько источников')
    distances = [3600*hypot((float(r['ra_deg'])-187.277915)*cos(radians(2.052388)),
                            float(r['dec_deg'])-2.052388) for r in rows]
    if max(distances) > 2.01:
        raise ValueError('Источник вне конуса')
    times = [float(r['mjd']) for r in rows]
    if times != sorted(times) or len(set(times)) != len(times):
        raise ValueError('Некорректная последовательность MJD')
    print('Экспозиции, MJD, отклонение до (угл. сек.)', len(rows), times[0], times[-1],
          round(max(distances), 4))
    for limit in (None, 5, 3):
        diagnostics(rows, limit)
    for key in ('w1_mag','w1_err','w2_mag','w2_err','w1rchi2','w2rchi2'):
        values = [float(r[key]) for r in rows]
        print(key, min(values), median(values), max(values))
    print('SHA-256', sha256(encode(rows)).hexdigest())


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    source = parser.add_mutually_exclusive_group()
    source.add_argument('--fetch', action='store_true', help='Получить таблицу напрямую из IRSA')
    source.add_argument('--stdin', action='store_true', help='Прочитать ответ IRSA из stdin')
    source.add_argument('--url', action='store_true', help='Показать запрос')
    parser.add_argument('--write', action='store_true', help='Сохранить отобранные измерения')
    args = parser.parse_args()
    if args.url:
        print(URL)
    elif args.stdin or args.fetch:
        if args.stdin:
            raw = sys.stdin.read()
        else:
            for attempt in range(3):
                try:
                    with urlopen(URL, timeout=90) as response:
                        raw = response.read().decode('ascii')
                    break
                except (ConnectionResetError, TimeoutError, IncompleteRead):
                    if attempt == 2:
                        raise
                    sleep(2**attempt)
        selected, rejected = extract(raw)
        print('Получено', len(selected)+sum(rejected.values()), 'исключено', dict(rejected))
        report(selected)
        if args.write:
            OUTPUT.write_bytes(encode(selected))
        elif OUTPUT.read_bytes() != encode(selected):
            raise SystemExit('Данные отличаются от локальной версии')
    else:
        with OUTPUT.open(encoding='ascii') as stream:
            report(list(csv.DictReader(stream)))
