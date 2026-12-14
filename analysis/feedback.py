"""Суточные импульсные отклики двух сетей. Данные иллюстративные."""
import csv
from fractions import Fraction as F
from pathlib import Path


def network(source, probe):
    """Состояния с нулевой предысторией. probe добавляется только к X."""
    if len(source) != len(probe):
        raise ValueError('Нужна общая временная шкала')
    source = list(map(F, source))
    x, y = [], []
    for t, b in enumerate(probe):
        x.append(F(b)+(source[t-4]/5 if t >= 4 else 0)+(y[t-12]/4 if t >= 12 else 0))
        y.append((3*source[t-13]/20 if t >= 13 else F(0))+
                 (2*x[t-12]/5 if t >= 12 else 0))
    return x, y


def passive(source, probe):
    """Два независимых положительных отклика общего источника без обмена X и Y."""
    if len(source) != len(probe):
        raise ValueError('Нужна общая временная шкала')
    x, y = list(map(F, probe)), [F(0)] * len(probe)
    for start, amplitude in enumerate(map(F, source)):
        if not amplitude:
            continue
        for shift in range(start, len(source), 24):
            for series, delay, weight in [(x, 4, F(1,5)), (x, 25, F(3,80)),
                                           (y, 13, F(3,20)), (y, 16, F(2,25))]:
                if shift+delay < len(series):
                    series[shift+delay] += weight*amplitude
            amplitude /= 10
    return x, y


def rows(last=192):
    zero = [F(0)]*(last+1)
    impulse = [F(1)]+zero[1:]
    x, y = network(impulse, zero)
    a, b = passive(impulse, zero)
    u, v = network(zero, impulse)
    i, j = passive(zero, impulse)
    for t in range(last+1):
        yield dict(day=t, source=impulse[t], x_loop=x[t], y_loop=y[t],
                   x_echo=a[t], y_echo=b[t], x_probe=u[t], y_probe=v[t],
                   x_passive=i[t], y_passive=j[t])


if __name__ == '__main__':
    data = list(rows())
    target = Path(__file__).resolve().parents[1]/'data'/'feedback.csv'
    with target.open('w', newline='', encoding='utf-8') as stream:
        writer = csv.DictWriter(stream, fieldnames=data[0].keys(), lineterminator='\n')
        writer.writeheader()
        for row in data:
            writer.writerow({k: format(float(v), '.14g') for k, v in row.items()})
    print('Общий импульс. Максимум разности по X и Y',
          max(abs(row[f'{key}_echo']-row[f'{key}_loop']) for row in data for key in 'xy'))
    print('Локальный импульс. Y(12), X(24)', data[12]['y_probe'], data[24]['x_probe'])
