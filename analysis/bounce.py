"""Численная проверка однородного отскока и классического сжатия."""

import csv
from math import isfinite, log2
from pathlib import Path


OUTPUT = Path(__file__).resolve().parents[1] / "data" / "bounce.csv"
STEPS = (100, 200, 400)  # число шагов на единицу x
FLUIDS = (0, 1 / 3, 1)


def exact(x, n, correction):
    """n = 3(1+w), correction = 1 для отскока и 0 для классики."""
    if not correction and x >= 0:
        raise ValueError("Классическое сжатие задано только при x < 0")
    d = x * x + correction
    return d ** (1 / n), 1 / d, 2 * x / (n * d)


def rk4(y, dx, n, correction):
    """Эволюция (A, r, h) без извлечения корня из уравнения Фридмана."""
    def rhs(state):
        a, r, h = state
        return a * h, -n * h * r, -2 / n * r * (1 - 2 * correction * r)

    def advance(slopes, step):
        return tuple(v + step * k for v, k in zip(y, slopes))

    k1 = rhs(y)
    k2 = rhs(advance(k1, dx / 2))
    k3 = rhs(advance(k2, dx / 2))
    k4 = rhs(advance(k3, dx))
    weighted = (a + 2 * b + 2 * c + d for a, b, c, d in zip(k1, k2, k3, k4))
    return advance(weighted, dx / 6)


def integrate(w, steps, correction, rows):
    n = 3 * (1 + w)
    start, end = -10 * steps, (10 if correction else -1) * steps
    y = exact(-10, n, correction)
    error = residual = 0.0
    for i in range(start, end + 1):
        x = i / steps
        reference = exact(x, n, correction)
        a, r, h = y
        if not all(map(isfinite, y)) or a <= 0 or r <= 0:
            raise ArithmeticError((w, x, y))
        if (i < 0 and h >= 0) or (i > 0 and h <= 0):
            raise ArithmeticError(f"Неверное направление эволюции при x={x}")
        constraint = h * h - 4 / n**2 * r * (1 - correction * r)
        error = max(error, *(abs(v - u) for v, u in zip(y, reference)))
        residual = max(residual, abs(constraint))
        if correction and steps == STEPS[-1] and i % (steps // 10) == 0:
            classical = exact(x, n, 0) if x < 0 else (None,) * 3
            rows.append((w, x, *reference, *y, constraint, *classical))
        if i != end:
            y = rk4(y, 1 / steps, n, correction)
    return error, residual


def main():
    rows = []
    for correction, name in [(1, "Отскок"), (0, "Классика")]:
        print(name, "   w      dx     макс. ошибка    невязка     порядок")
        for w in FLUIDS:
            previous = None
            for steps in STEPS:
                error, residual = integrate(w, steps, correction, rows)
                order = log2(previous / error) if previous else None
                print(f"{w:12.5g} {1/steps:8.4f} {error:14.6e} {residual:13.6e}",
                      f"{order:8.4f}" if order is not None else "")
                if steps == STEPS[-1] and (
                    error > 1e-10 or residual > 1e-11 or not 3.8 < order < 4.3
                ):
                    raise ArithmeticError("Проверка точности или сходимости не пройдена")
                previous = error

    OUTPUT.parent.mkdir(exist_ok=True)
    with OUTPUT.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(["w", "x", "A", "r", "h", "A_rk4", "r_rk4", "h_rk4",
                         "friedmann_residual", "A_classical", "r_classical", "h_classical"])
        writer.writerows(rows)


if __name__ == "__main__":
    main()
