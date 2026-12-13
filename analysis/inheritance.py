"""Точные вероятности и независимая симуляция ветвления точных копий."""

import csv
import math
from pathlib import Path
from random import Random

BITS, MU, GENERATIONS = 1024, 2, 6
TRIALS, SEED = 200_000, 20261213
OUT = Path(__file__).resolve().parents[1] / "data" / "inheritance.csv"


def fidelity(bits, p):
    """None означает, что нет носителя. Случайное угадывание исключено."""
    if p is None:
        return 0.0
    if bits <= 0 or not 0 <= p <= 0.5:
        raise ValueError("Нужны B > 0 и 0 ≤ p ≤ 1/2")
    return math.exp(bits * math.log1p(-p))


def survival(mean, generations):
    s = 1.0
    yield s
    for _ in range(generations):
        s = -math.expm1(-mean * s)
        yield s


def simulate(q, seed):
    """Сначала генерируем потомков Пуассона, затем сохраняем каждую копию с шансом q."""
    random = Random(seed).random
    cutoff = math.exp(-MU)
    alive = [TRIALS] + [0] * GENERATIONS
    for _ in range(TRIALS):
        size = 1
        for n in range(1, GENERATIONS + 1):
            copies = 0
            for _ in range(size):
                product = random()
                while product > cutoff:
                    copies += random() < q
                    product *= random()
            if copies == 0:
                break
            alive[n] += 1
            size = copies
    return alive


def main():
    assert fidelity(BITS, 0) == 1
    assert list(survival(MU * fidelity(BITS, None), 2)) == [1, 0, 0]
    p_crit = -math.expm1(-math.log(MU) / BITS)
    assert math.isclose(MU * fidelity(BITS, p_crit), 1)
    rows = []
    for i, p in enumerate((0.001, 0.0005)):
        q = fidelity(BITS, p)
        mean = MU * q
        seed = SEED + i
        # Отдельный контроль q по независимым испытаниям отдельных битов.
        draw = Random(seed + 100).random
        blocks = 8192
        intact = sum(all(draw() >= p for _ in range(BITS)) for _ in range(blocks))
        assert abs(intact / blocks - q) < 5 * math.sqrt(q * (1 - q) / blocks)
        alive = simulate(q, seed)
        for n, s in enumerate(survival(mean, GENERATIONS)):
            estimate = alive[n] / TRIALS
            se = math.sqrt(s * (1 - s) / TRIALS)
            assert abs(estimate - s) <= 5 * se
            values = (q, mean, mean**n, s, estimate, se)
            rows.append([BITS, p, MU, n, *(f"{v:.12g}" for v in values),
                         alive[n], TRIALS, seed])
        print(f"p={p}  S₆={s:.8f}  Монте-Карло={estimate:.6f}  σ={se:.6f}")
    OUT.parent.mkdir(exist_ok=True)
    with OUT.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(["bits", "p", "mu", "n", "q", "m", "expected_count",
                         "survival", "mc_survival", "mc_se", "alive", "trials", "seed"])
        writer.writerows(rows)


if __name__ == "__main__":
    main()
