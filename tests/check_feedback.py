"""Сравнение на рациональных данных и независимый перебор оптических путей."""
import csv
from fractions import Fraction as F
from pathlib import Path
import random
import sys


ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/'analysis'))
import feedback as model


def paths(n, source, probe):
    # Из единицы энергии X к наблюдателю попадает половина, к Y — 2/5.
    # Y излучает половину к наблюдателю и четверть в сторону X.
    x, y = [F(0)]*n, [F(0)]*n
    arrivals = [(4, x, F(2,5)*source), (13, y, F(3,10)*source), (0, x, 2*probe)]
    while arrivals:
        t, node, amount = arrivals.pop()
        if t >= n or not amount:
            continue
        node[t] += amount/2
        target, ratio = (y, F(2,5)) if node is x else (x, F(1,4))
        arrivals.append((t+12, target, ratio*amount))
    return x, y


def check():
    with (ROOT/'data'/'feedback.csv').open() as stream:
        data = [{k: F(v) for k, v in row.items()} for row in csv.DictReader(stream)]
    n = len(data)
    assert n == 193 and data == list(model.rows(n-1))
    x, y = paths(n, 1, 0)
    a, b = paths(n, 0, 1)
    for t, row in enumerate(data):
        assert row['day'] == t and row['source'] == (t == 0)
        assert row['x_loop'] == row['x_echo'] == x[t]
        assert row['y_loop'] == row['y_echo'] == y[t]
        assert row['x_probe'] == a[t] and row['y_probe'] == b[t]
        assert row['x_passive'] == (t == 0) and row['y_passive'] == 0
    assert x[28] == F(1,50) and y[37] == F(3,200)
    assert a[24] == F(1,10) and b[12] == F(2,5)
    assert 0 < F(19,72)-sum(x) < F(1,10**8)
    assert 0 < F(23,90)-sum(y) < F(1,10**8)
    assert F(19,72)+F(23,90) == F(187,360) < 1
    rng = random.Random(66527)
    for length in (1, 13, 25, 79, 193, 401):
        source = [F(rng.randrange(-60, 61), 60) for _ in range(length)]
        zero = [F(0)] * length
        assert model.network(source, zero) == model.passive(source, zero)
        # Локальный импульс должен проявляться и поверх общего сигнала.
        impulse = [F(1)] + zero[1:]
        base = model.network(source, zero)
        full = model.network(source, impulse)
        response = paths(length, 0, 1)
        for i in (0, 1):
            assert [u-v for u, v in zip(full[i], base[i])] == response[i]
    print('Проверены 193 строки, независимый учёт путей и шесть входных рядов.')


if __name__ == '__main__':
    check()
