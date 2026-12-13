"""Сферическая конформная волна на фиксированном продолжении qOS.

Единицы R_b=c=1. Эволюция двух знаков от начальных данных в пыли до
статического детектора y=4 в будущей внешней области. Только стандартная
библиотека. Обоснование и ограничения расчёта в notes/one-bit.md.
"""

import csv
from math import exp, fsum, log2, sqrt
from pathlib import Path

from comparisons import MINIMUM, THRESHOLD, exterior, zero

DATA = Path(__file__).resolve().parents[1] / "data"
KAPPA, DELTA, SOURCE, DETECTOR = 2.13, 0.04, 0.94, 4.0
C = 1.5 * sqrt(KAPPA)
V0 = 2 - DELTA
M_BOUND = DELTA * KAPPA * 2.4 * (3 / 16) / 4
ERROR_BOUND = M_BOUND / (1 - M_BOUND)


def scale(x):
    return (1 + x*x)**(1/3)


def eta(x, n=1024):
    step = x/n
    area = fsum((4 if j % 2 else 2) / scale(step*j) for j in range(1, n))
    return (1 + area + 1/scale(x)) * step / (3*C)


def inverse_time(t):
    a, b = 0., 30.
    for _ in range(55):
        mid = (a+b)/2
        if eta(mid) < abs(t):
            a = mid
        else:
            b = mid
    return (a+b) / 2 * (-1 if t < 0 else 1)


def proof_checks():
    # Верхняя и нижняя прямоугольные суммы для убывающего 1/A.
    def bounds(x, n):
        h = x/n
        middle = fsum(1/scale(h*j) for j in range(1, n))
        return (middle+1/scale(x))*h/C, (middle+1)*h/C

    assert KAPPA > THRESHOLD and exterior(scale(1.943), KAPPA) > 0
    assert bounds(1.943, 64)[1] < .718
    assert bounds(2.9, 128)[1] < .96 and bounds(3.5, 128)[0] > 1.04
    assert 2 < scale(2.9) < scale(3.5) < 2.4
    assert SOURCE+DELTA < 1 and 2*SOURCE-DELTA-1 > .718
    assert ERROR_BOUND < .01
    roots = [zero(1, MINIMUM, KAPPA), zero(MINIMUM, 4, KAPPA)]
    for y in roots:
        x = sqrt(y**3-1)
        print(f"Граница  y={y:.9f}  x={x:.9f}  η={eta(x):.9f}")
    print(f"m ≤ {M_BOUND:.9f}   |ψ/A₀ − знак| ≤ {ERROR_BOUND:.9f}")


def pulse(z):
    return exp(1 - 1/(1-z*z)) if abs(z) < 1 else 0.


def initial(u, sign):
    """Поле ψ и производная ∂ηψ при η=-SOURCE. Нечётное продолжение по радиусу."""
    z = (abs(u)-SOURCE)/DELTA
    if abs(z) >= 1:
        return 0., 0.
    value = -sign * (1 if u >= 0 else -1) * pulse(z)
    return value, -value * 2*z / (DELTA*(1-z*z)**2)


def initial_to_edge(n, sign):
    """Формула Даламбера с квадратурой по данным до коллапса.

    На ребре V=V0 аргументы ψ_i равны -SOURCE-U и SOURCE+V0.
    Учитываем оба куска нечётно продолженного носителя начального импульса.
    """
    h = 2*DELTA/n
    # Квадратура Гаусса по двум точкам в каждой ячейке интеграла скорости.
    def integrate(left, count):
        return h/2 * fsum(initial(left + h*(j+.5+d), sign)[1]
                          for j in range(count) for d in (-.5/sqrt(3), .5/sqrt(3)))
    full = integrate(SOURCE-DELTA, n)
    edge = []
    for i in range(n+1):
        s = -DELTA + i*h
        left = -SOURCE-s
        data = initial(left, sign)[0]
        # На отрицательной полуоси интегрируем от left до -SOURCE+DELTA.
        integral = full + integrate(left, i)
        edge.append((data+integral)/2)
    # Носитель граничит с нулевой характеристикой. Убираем шум округления.
    assert abs(edge[0]) < 1e-11
    edge[0] = 0.
    return edge


def surface(n, columns):
    """Данные мировой линии поверхности в узлах и четвертях шага."""
    h = 2*DELTA/n/4
    x = inverse_time(1 - DELTA)
    radii, dp, dq = [], [], []
    for _ in range(4*columns+1):
        a = scale(x)
        beta = sqrt(KAPPA)*x/a**2
        assert 0 < beta < 1
        radii.append(a)
        dp.append(a/(1+beta))
        dq.append(a/(1-beta))
        k1 = C*a
        k2 = C*scale(x+h*k1/2)
        k3 = C*scale(x+h*k2/2)
        k4 = C*scale(x+h*k3)
        x += h*(k1+2*k2+2*k3+k4)/6
    return radii, dp, dq


def advance_radius(y, j, step, dq):
    """Вдоль U = const решаем dy/dV = f(y) Q'(V)/2 методом Рунге — Кутты."""
    dt = step/2
    k1 = exterior(y, KAPPA)*dq[j]
    # dq задаётся через h/4, один шаг луча охватывает четыре индекса.
    k2 = exterior(y+dt*k1/2, KAPPA)*dq[j+2]
    k3 = exterior(y+dt*k2/2, KAPPA)*dq[j+2]
    k4 = exterior(y+dt*k3, KAPPA)*dq[j+4]
    return y+dt*(k1+2*k2+2*k3+k4)/6


def solve(n, sign):
    """Характеристическая сетка U∈[-δ,δ], V∈[2-δ,2.76].

    Интегрируем ∂U∂Vψ=-Kψ по каждой ячейке. Внутри пыли K=0.
    Через центр пересечённой ячейки проходит граница, снаружи половина площади.
    """
    assert n % 2 == 0 and sign in (-1, 0, 1)
    cols, h = 10*n, 2*DELTA/n
    radii, dp, dq = surface(n, cols+1)
    trace = initial_to_edge(n, sign)
    previous = [0.] * (cols+1)
    output = [(-DELTA, 0.)]
    for i in range(n):
        row = [0.] * (cols+1)
        # Внутри K=0. Возвращённая снаружи часть волны переносится вдоль V.
        for j in range(i+1):
            row[j] = trace[i+1] + previous[j] - previous[0]
        mid = 4*i+2
        y = radii[mid]         # y в центре диагональной ячейки
        y_end = radii[mid+2]   # y на её верхней по U стороне
        positions = [(y_end, i+1)]
        for j in range(i, cols):
            if j > i:
                y = advance_radius(y, 4*j-2, h, dq)
            f = exterior(y, KAPPA)
            potential = KAPPA * (y**-3 - 5*y**-6)
            kernel = dp[mid] * dq[4*j+2] * f * potential / 4
            weight = h*h*kernel*(.5 if j == i else 1)/4
            row[j+1] = ((1-weight)/(1+weight))*(row[j]+previous[j+1])-previous[j]
            if j > i and (len(positions)<2 or positions[-2][0] <= DETECTOR):
                y_end = advance_radius(y_end, 4*j, h, dq)
                positions.append((y_end, j+1))
        # Значение в фиксированной точке без смещения детектора на ближайший узел.
        nodes = positions[-4:]
        assert len(nodes)==4 and nodes[1][0] <= DETECTOR <= nodes[2][0]
        received = 0.
        for r, j in nodes:
            value = row[j]
            for rr, jj in nodes:
                if j != jj:
                    value *= (DETECTOR-rr)/(r-rr)
            received += value
        output.append(((i+1)*h-DELTA, received))
        previous = row
    return output


def save(name, header, rows):
    with (DATA / name).open('w', newline='', encoding='utf-8') as stream:
        writer = csv.writer(stream, lineterminator='\n')
        writer.writerow(header.split())
        writer.writerows(rows)


def main():
    DATA.mkdir(exist_ok=True)
    proof_checks()
    assert all(y == 0 for _, y in solve(32, 0))
    convergence, prev, change = [], None, None
    for n in (40, 80, 160, 320, 640):
        plus = solve(n, 1)
        peak = plus[n//2][1]
        new_change = None if prev is None else max(
            abs(plus[2*j][1]-value) for j, (_, value) in enumerate(prev))
        order = None if change is None else log2(change/new_change)
        change, prev = new_change, plus
        convergence.append((n, 2*DELTA/n, peak, change, order))
        print(f"N={n:4d}  ψ(0,4)/A₀={peak:.12f}   D∞={change}   порядок={order}")
    minus = solve(n, -1)
    assert 1.8 < order < 2.2 and change < 1e-6
    assert abs(1-peak) <= ERROR_BOUND and minus[n//2][1] < 0
    for (_, yp), (_, ym) in zip(plus, minus):
        assert abs(yp+ym) < 1e-11
    save("bit-convergence.csv", "N step psi_at_U0 delta_inf order", convergence)
    save("bit-wave.csv", "U incident_plus received_plus received_minus",
         ((s, pulse(s/DELTA), yp, ym) for (s, yp), (_, ym) in zip(plus, minus)))
    print("Контроль без импульса и проверка обоих знаков пройдены.")


if __name__ == "__main__":
    main()
