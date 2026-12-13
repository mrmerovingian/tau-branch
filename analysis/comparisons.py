"""Проверки альтернативных допущений. Все величины, кроме радиусов в compact.csv, безразмерны."""

import csv
from math import expm1, isclose, log, sqrt
from pathlib import Path
from random import Random

from baseline import G, C, EARTH_KG, SUN_KG
from inheritance import BITS, MU, GENERATIONS, TRIALS, SEED, fidelity, survival


DATA = Path(__file__).resolve().parents[1] / "data"
MINIMUM = 4 ** (1/3)
THRESHOLD = 4 ** (4/3) / 3


def save(name, header, rows):
    with (DATA / name).open("w", encoding="utf-8", newline="") as file:
        writer = csv.writer(file, lineterminator="\n")
        writer.writerow(header.split())
        writer.writerows(rows)


def exterior(y, k):
    """y = R/R_b >= 1, k = 2GM/(c²R_b). Модифицированная метрика для пыли."""
    return 1 - k * (1 - y**-3) / y


def zero(a, b, k):
    left = exterior(a, k)
    assert left * exterior(b, k) < 0
    for _ in range(60):
        middle = (a + b) / 2
        if exterior(middle, k) * left > 0:
            a = middle
        else:
            b = middle
    root = (a + b) / 2
    assert abs(exterior(root, k)) < 1e-13
    return root


def junctions():
    rows = []
    for k in (1, 2, THRESHOLD, 2.2, 3, 5):
        roots = []
        if k > THRESHOLD:
            roots = [zero(1, MINIMUM, k), zero(MINIMUM, k + 1, k)]
        elif k == THRESHOLD:
            roots = [MINIMUM]
        minimum = exterior(MINIMUM, k)
        assert isclose(minimum, 1 - k / THRESHOLD, abs_tol=1e-14)
        # Геометрическая масса на сопутствующей границе, в единицах M.
        for j in range(-100, 101):
            x = j/10
            y = (1 + x*x)**(1/3)
            inside = x*x/(1+x*x)
            outside = y * (1-exterior(y, k)) / k
            assert isclose(inside, outside, abs_tol=1e-14)
        rows.append((k, minimum, len(roots), *roots, *([''] * (2-len(roots)))))
        print(f"κ = {k:.5f}   min f = {minimum:.6f}   корни {roots}")
    save("junction.csv", "kappa f_min distinct_roots y_first y_second", rows)


def common_error(q, seed):
    """Один сбой в родительской записи влияет на всех её прямых потомков."""
    random = Random(seed).random
    cutoff = 1 + expm1(-MU)
    alive = [TRIALS] + [0]*GENERATIONS
    for _ in range(TRIALS):
        size = 1
        for n in range(1, GENERATIONS + 1):
            copies = 0
            for _ in range(size):
                if random() >= q:
                    continue
                product = random()
                while product > cutoff:
                    copies += 1
                    product *= random()
            if copies == 0:
                break
            alive[n] += 1
            size = copies
    return alive


def correlations():
    rows = []
    for i, p in enumerate((.001, .0005)):
        q = fidelity(BITS, p)
        seed = SEED + 10 + i
        alive = common_error(q, seed)
        common = 1
        for n, independent in enumerate(survival(MU*q, GENERATIONS)):
            if n:
                common = -q * expm1(-MU * common)
            se = sqrt(common * (1-common) / TRIALS)
            observed = alive[n] / TRIALS
            assert common <= independent and abs(observed-common) <= 5*se
            rows.append((BITS, p, MU, n, independent, common, observed, se, TRIALS, seed))
        print(f"p = {p}   S₆ = {independent:.6f}   T₆ = {common:.6f}   МК = {observed:.6f}")
    save("correlation.csv", "bits p mu n independent common mc_common se trials seed", rows)


def upper_limit(efficiencies, alpha=.05):
    """Односторонняя граница для нуля обнаружений без фона, независимые цели."""
    def log_p0(f):
        return sum(log(1-f*q) for q in efficiencies)
    if all(q < 1 for q in efficiencies) and log_p0(1) > log(alpha):
        return None
    a, b = 0, 1
    for _ in range(52):
        middle = (a+b)/2
        if log_p0(middle) > log(alpha):
            a = middle
        else:
            b = middle
    return (a+b)/2


def planning():
    rows = []
    for n in (10, 30, 60, 100, 300):
        for efficiency in (.1, .5, .9):
            limit = upper_limit([efficiency]*n)
            exact = (1 - .05**(1/n))/efficiency
            assert (limit is None and exact > 1) or isclose(limit, exact)
            rows.append((n, efficiency, .1, (1-.1*efficiency)**n, limit))
    save("planning.csv", "N efficiency assumed_fraction P_zero upper_95_if_zero", rows)
    print("Планирование при N = 60, эффективность 50 %, f₉₅ =", upper_limit([.5]*60))


def compactness():
    rows = []
    for name, mass in (("earth", EARTH_KG), ("sun", SUN_KG), ("unit", C*C/(2*G))):
        rs = 2*G*mass/C**2
        for i in range(-20, 91):
            radius = 10**(i/10)
            rows.append((name, mass, rs, radius, rs/radius))
    save("compact.csv", "object M_kg Rs_m R_m compactness", rows)


if __name__ == "__main__":
    DATA.mkdir(exist_ok=True)
    junctions()
    correlations()
    planning()
    compactness()
