"""Независимая сверка наблюдательного окна NEOWISE без импорта модели."""
from collections import Counter
import csv
from decimal import Decimal
from fractions import Fraction as F
from math import erfc, exp, fsum, isclose, log10, pi, sqrt
from pathlib import Path
from shutil import copyfile
import subprocess
import sys
from tempfile import TemporaryDirectory


ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT/'data'
DAY = 100_000_000
STEP = DAY*1158//1000


def read(name):
    with (DATA/name).open(encoding='ascii') as stream:
        return list(csv.DictReader(stream))


def regenerate():
    """Запуск генератора в отдельном каталоге. Опубликованные таблицы не меняются."""
    with TemporaryDirectory() as tmp:
        work = Path(tmp)
        (work/'analysis').mkdir()
        (work/'data').mkdir()
        script = work/'analysis'/'cadence.py'
        copyfile(ROOT/'analysis'/'cadence.py', script)
        copyfile(DATA/'quasar-observed.csv', work/'data'/'quasar-observed.csv')
        subprocess.run([sys.executable, '-B', str(script)], cwd=work,
                       check=True, stdout=subprocess.DEVNULL)
        for name in ('visits.csv', 'cadence.csv'):
            assert (work/'data'/name).read_text() == (DATA/name).read_text(), name


def exact(value, scale):
    num = F(value)*scale
    assert num.denominator == 1
    return num.numerator


def schedule(times):
    # Все положительные интервалы с кратностями. Каждая ненулевая разность
    # задержек задаёт ровно одно направление упорядоченной пары экспозиций.
    gaps = [a-b for i,a in enumerate(times) for b in times[:i]]
    short = max(x for x in gaps if x <= 10*DAY)
    long = min(x for x in gaps if x > 10*DAY)
    cache = {}
    for j in range(9):
        lags = Counter(abs(x-y+24*(p-q))*STEP
                       for p in range(j+1) for q in range(j+1)
                       for x in (4,25) for y in (13,16))
        assert min(lags) > DAY and sum(lags.values()) == 4*(j+1)**2
        for lag in lags.keys()-cache.keys():
            delta = [abs(dt-lag) for dt in gaps]
            cache[lag] = min(lag, min(delta)), sum(d < DAY for d in delta)
        yield short, long, min(cache[t][0] for t in lags), sum(
            mult*cache[t][1] for t, mult in lags.items())


def visit_check(observations, visits):
    # Привязка к первой экспозиции в визите, а не к предыдущему кадру.
    groups = []
    for row in observations:
        if not groups or Decimal(row['mjd'])-Decimal(groups[-1][0]['mjd']) > 10:
            groups.append([])
        groups[-1].append(row)
    assert len(groups) == len(visits) == 22
    for i,(group, row) in enumerate(zip(groups, visits), 1):
        n = len(group)
        assert int(row['visit']) == i and int(row['n']) == n
        for source, target in (('mjd','mjd'),('w1_mag','W1'),('w2_mag','W2')):
            values = sorted(Decimal(r[source]) for r in group)
            med = (values[(n-1)//2]+values[n//2])/2
            assert abs(Decimal(row[target])-med) < Decimal('1e-11')


def color_check(rows, result):
    # Минимальный множитель ширины интервалов, допускающий общий цвет.
    cells = [(exact(r['w1_mag'],1000)-exact(r['w2_mag'],1000),
              exact(r['w1_err'],1000)+exact(r['w2_err'],1000)) for r in rows]
    def compatible(z):
        return max(c-z*u for c,u in cells) <= min(c+z*u for c,u in cells)
    z = F(result['color_z'])
    assert not compatible(z-F(1,10**12)) and compatible(z+F(1,10**12))
    critical = float(result['threshold'])
    assert isclose(2*len(rows)*erfc(critical/sqrt(2)), .05, rel_tol=1e-11)
    assert compatible(F(result['threshold'])) == (int(result['cut']) != 0)


def normal_cdf(z):
    if z >= 10:
        return 1.
    n = 2048
    h = z/n
    # Интеграл плотности от 0 до z вместо функции ошибок генератора.
    terms = ((4 if i%2 else 2)*exp(-.5*(h*i)**2) for i in range(1,n))
    return .5+h*(1+fsum(terms)+exp(-.5*z*z))/(3*sqrt(2*pi))


def accuracy(rows, depth, fixed):
    # Суммарные массы полных откликов X и Y после удаления первых depth+1 повторов.
    energy = 0.
    for band, weight in [('w1_err',F(19,72)), ('w2_err',F(23,90))]:
        inverse_variance = sum(1/(F(1,200) if fixed else F(r[band]))**2 for r in rows)
        tail = weight/10**(depth+1)
        bound = 2.5*log10(exp(1))*float(tail)
        assert 2.5*log10(1+float(tail)) <= bound
        energy += float(inverse_variance)*bound**2
    return normal_cdf(sqrt(energy)/2)


def check():
    regenerate()
    raw, summary, visits = map(read, ('quasar-observed.csv', 'cadence.csv', 'visits.csv'))
    assert (len(raw), len(summary), len(visits)) == (220,27,66)
    for cut, count, first in ((0,220,154), (5,194,104), (3,138,68)):
        selected = [r for r in raw if not cut or
                    all(Decimal(r[key]) < cut for key in ('w1rchi2','w2rchi2'))]
        times = [exact(r['mjd'],DAY) for r in selected]
        assert times == sorted(set(times)) and len(times) == count
        visit_check(selected, [r for r in visits if int(r['cut']) == cut])
        cases = [r for r in summary if int(r['cut']) == cut]
        assert len(cases) == 9
        color_check(selected, cases[0])
        for j, (short, long, distance, pairs) in enumerate(schedule(times)):
            row = cases[j]
            assert (int(row['j']), int(row['n']), int(row['visits'])) == (j,count,22)
            assert all(cases[0][k] == row[k] for k in ('color_z','threshold'))
            assert tuple(exact(row[k],DAY) for k in ('short','long','distance')) == (
                short, long, distance)
            assert pairs == int(row['overlaps']) and (pairs > 0) == (j >= 6)
            if j == 6:
                assert pairs == first
            if pairs:
                assert row['upper'] == row['floor_upper'] == ''
            else:
                for key in ('upper','floor_upper'):
                    value = accuracy(selected, j, key == 'floor_upper')
                    assert abs(float(row[key])-value) < 1e-12
                assert .5 <= float(row['upper']) <= float(row['floor_upper']) <= 1
        print(f'Срез {cut}, кадров {count}, перекрытий при j=6 — {first}.')


if __name__ == '__main__':
    check()
