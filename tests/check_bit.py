"""Независимая сертификация строгих численных неравенств из notes/one-bit.md.

Дроби и целочисленные степени. Расчёт волновой сетки здесь не вызывается.
"""
import csv
from fractions import Fraction as F
from math import isqrt
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
K, D = F(213, 100), F(1, 25)
UNIT = 10**12


def root_interval(value, n):
    target = value.numerator * UNIT**n // value.denominator
    if n == 2:
        lo = isqrt(target)
    elif n == 3:
        lo, hi = 0, target + 1
        while hi-lo > 1:
            mid = (hi+lo)//2
            if mid**n <= target:
                lo = mid
            else:
                hi = mid
    else:
        raise ValueError(n)
    pair = F(lo, UNIT), F(lo+1, UNIT)
    assert pair[0]**n <= value <= pair[1]**n
    return pair


def eta_bounds(x, n, k=K):
    # Прямоугольные суммы, поскольку (1+x²)^(-1/3) убывает.
    step = x/n
    values = [root_interval(1/(1+(step*i)**2), 3) for i in range(n+1)]
    lower, upper = root_interval(k, 2)
    return (2*step*sum(v[0] for v in values[1:])/(3*upper),
            2*step*sum(v[1] for v in values[:-1])/(3*lower))


def proofs():
    x = F(1943, 1000)
    # Простые корни и положение внешнего нуля.
    assert 27*K**3 > 256
    assert x*x > 3 and (1+x*x)**4 > K**3*x**6
    horizon_upper = eta_bounds(x, 64)[1]
    assert horizon_upper < F(718, 1000)
    assert 2*F(94,100)-D-1 > horizon_upper
    assert eta_bounds(F(29, 10), 128)[1] < 1-D
    assert eta_bounds(F(7, 2), 128)[0] > 1+D
    assert 2**3 < 1+F(29, 10)**2 < 1+F(7, 2)**2 < F(12, 5)**3
    assert eta_bounds(F(476,100), 64, F(3))[0] > F(1076,1000)
    assert (1+F(476,100)**2)**4 < 27*F(476,100)**6
    m = D*K*F(12,5)*F(3,16)/4
    err = m/(1-m)
    assert m == F(9585, 1000000)
    assert err < F(9678, 1000000) < F(1,100)
    print(f"Строгое ограничение для отклонения — {err} < 0,009678.")
    return err


def tables(err):
    with (ROOT/'data/bit-wave.csv').open(encoding='utf-8') as file:
        data = list(csv.reader(file))[1:]
    assert len(data) == 641
    for j, row in enumerate(data):
        time, pulse, plus, minus = map(F, row)
        assert abs(time - (j-320)*D/320) < F(1, 10**14)
        assert plus == -minus
        if j <= 320:
            assert abs(plus-pulse) < err
        if j == 320:
            assert pulse == 1 and plus > F(99,100) and minus < -F(99,100)
    print("Таблица соответствует оценке на передней половине импульса.")


if __name__ == '__main__':
    tables(proofs())
