"""Локальный контроль §3 notes/return-cost.md. Запуск python3 -B tests/check_exchange_null.py.

Решаем смешанную систему (J11) с поворотом (J9), проверяем и цену (J10).
На u=0 берём f=8 sin(2πv/l). Интеграл f равен нулю точно. На v=0
берём Φ_u=4. На обеих сторонах R=r² линейно убывает. Если a=-R_i,
то нулевая связь даёт σ_i=a/(4R)-R|Ψ_i|²/(2a) при постоянном a.
Поэтому граничные метрики совпадают без подгонки. Пара (X,Y) записана
одним комплексным числом, вещественное скалярное произведение стандартно.

Это гладкий суррогат при фиксированных l и амплитудах. Уменьшаем только
координатную ширину h. Возврат эталона точен на начальном луче, в дальнем
углу есть поправка порядка h. Сравнение в общих метках и проверка сходимости
на конечных сетках не доказывают экспоненциальную оценку семейства Т,
близость кривизны или получение разных выходов при одних данных для поля.
"""

from math import cos, cosh, exp, hypot, log, pi, sin, sqrt, tanh


L, LAMBDA, A, U, FMAX = 0.25, 0.25, 0.5, 4.0, 8.0


def primitive(values, step, start=0.0):
    """Первообразная по трапециям, включая начальную точку."""
    out = [start]
    for left, right in zip(values, values[1:]):
        out.append(out[-1] + (step / 2) * (left + right))
    return out


def incoming(n, d):
    # Знак d задаёт η. Значения σ используют точный интеграл R f².
    row, f = [], []
    k = 4 * pi / L
    for j in range(n + 1):
        v = L * j / n
        R = 1 - A * v
        b = FMAX * sin(k * v / 2)
        y = d * tanh(b)
        x = 1 / cosh(b) if abs(d) == 1 else sqrt(1 - y * y)
        assert abs(hypot(x, y) - 1) < 1e-14
        integ = v - A * v*v/2 - R * sin(k*v)/k - A * (1 - cos(k*v))/k**2
        sigma = -1 - log(R)/4 - FMAX**2 * integ/(4*A)
        f.append(b)
        row.append((R, A, sigma, sqrt(R)*b*complex(x, y)))
    return row, f


def rhs(u, row, dv):
    """По v находим p, P, σ_u. Возвращаем производные R, q, σ, W по u."""
    area = [0.5*(1 - LAMBDA*R)*exp(2*s) for R, q, s, W in row]
    p = primitive(area, dv, A)
    P = primitive([a*W/(2*R) for a, (R, q, s, W) in zip(p, row)],
                  dv, U*sqrt(1 - A*u))
    mix = [a*q/(4*R**2) + exp(2*s)/(4*R) - (b.conjugate()*W).real/(2*R)
           for a, b, (R, q, s, W) in zip(p, P, row)]
    Ru = 1 - A*u
    su = primitive(mix, dv, A/(4*Ru) - Ru*U**2/(2*A))
    return [(-a, da, ds, q*b/(2*R))
            for a, da, ds, b, (R, q, s, W) in zip(p, area, su, P, row)], P


def integrate(h, d, m, n):
    du, dv = h/m, L/n
    row, f = incoming(n, d)
    rows, top, costs = [], [], None
    for i in range(m + 1):
        u = i*du
        k1, P = rhs(u, row, dv)
        assert all(R > 0 and q > 0 and k[0] < 0 for (R, q, s, W), k in zip(row, k1))
        rows.append(row)
        top.append(P[-1]/sqrt(row[-1][0]))
        if i == 0:
            field_v = [W/sqrt(R) for R, q, s, W in row]
            side = primitive(field_v, dv)[-1]
            chi1 = primitive([abs(w-b) for w, b in zip(field_v, f)], dv)[-1]
            chi = primitive([abs(w-b*p/abs(p))
                             for w, b, p in zip(field_v, f, P)], dv)[-1]
            costs = (side, chi1, chi)
        if i == m:
            break
        # Явный метод средней точки по u.
        middle = [tuple(x + du*k/2 for x, k in zip(z, dz)) for z, dz in zip(row, k1)]
        k2, _ = rhs(u + du/2, middle, dv)
        row = [tuple(x + du*k for x, k in zip(z, dz)) for z, dz in zip(row, k2)]

    # Независимый обход угла и интегральная форма связи по v в последней строке.
    corner = costs[0] + primitive(top, du)[-1]
    other = U*h + primitive([W/sqrt(R) for R, q, s, W in row], dv)[-1]
    source = [q/(4*R) - abs(W)**2/(2*q) for R, q, s, W in row]
    residual = max(abs(s - row[0][2] - log(q/row[0][1])/2 - I)
                   for (R, q, s, W), I in zip(row, primitive(source, dv)))
    return rows, corner, costs, residual, abs(corner-other)


def compare(h, m, n):
    ref, x, initial, _, _ = integrate(h, 0, m, n)
    rot, y, costs, constraint, path = integrate(h, 0.8, m, n)
    assert abs(initial[0]) < 1e-14 and abs(x) < 5*h
    dr = ds = 0
    for a, b in zip(ref, rot):
        for (R, q, s, W), (R1, q1, s1, W1) in zip(a, b):
            dr = max(dr, abs(sqrt(R)-sqrt(R1)))
            ds = max(ds, 2*abs(s-s1))
    assert abs(y.imag - costs[0].imag) < h
    return dr, ds, y.imag, constraint, path


def main():
    # В (J5) p ≤ A + L exp(-2)/2, R ≥ 1-AL, |P| ≥ U-p_max F/(2√R_min).
    F = 2*L*FMAX/pi
    ratio = (A + L*exp(-2)/2)/(2*sqrt(1 - A*L))
    bound = ratio/(U-ratio*F)
    for d in (0.8, 1.0):
        a, corner, costs, _, _ = integrate(0.01, d, 16, 512)
        b, reflected, _, _, _ = integrate(0.01, -d, 16, 512)
        assert reflected == corner.conjugate()
        assert all(x[:3] == y[:3] for u, v in zip(a, b) for x, y in zip(u, v))
        side, chi1, chi = costs
        minimum = F*sqrt(2 - 2*sqrt(1 - (side.imag/F)**2))
        assert abs(side.real) < 1e-13 and 0.97*d*F < side.imag < d*F
        assert minimum <= chi1 <= (1 + bound*F)*chi
        print(f"d={d}  Y_side={side.imag:.8f}  lower={minimum:.8f}  chi1={chi1:.8f}  chi={chi:.8f}")

    print("m n h max|Δr| max|ΔlnΩ²| Y_D constraint path")
    def run(h, m, n):
        out = compare(h, m, n)
        print(m, n, h, *(f"{x:.8g}" for x in out))
        return out

    coarse, medium, fine = (run(0.04, 16*i, 128*i) for i in (1, 2, 4))
    for a, b, c in zip(coarse, medium, fine):
        assert abs(c-b) < 0.4*abs(b-a)
    assert fine[3] < 0.001 and fine[4] < 1e-5
    prev = fine
    for h in (0.02, 0.01, 0.005, 0.0025):
        cur = run(h, 64, 512)
        assert 0 < cur[0] < 0.65*prev[0] and 0 < cur[1] < 0.65*prev[1]
        assert cur[2] > 0.48
        prev = cur


if __name__ == "__main__":
    main()
