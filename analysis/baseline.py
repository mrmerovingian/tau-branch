"""Опорная космология, компактность и вырожденность модели обнаружений."""

import csv
from math import asinh, exp, fsum, isclose, sqrt
from pathlib import Path


H0 = 67.4  # км / (с Мпк)
OMEGA_M = 0.315
OMEGA_R = 0.000092
MPC_M = 3.0856775814913673e22
GYR_S = 31_557_600e9
HUBBLE_TIME_GYR = MPC_M / (H0 * 1000 * GYR_S)
G = 6.67430e-11
C = 299_792_458
EARTH_KG = 5.9722e24
SUN_KG = 1.98847e30
REDSHIFTS = (0, 1, 3, 10, 100, 1100)


def age_gyr(a, n=4096, radiation=OMEGA_R):
    """Составная формула Симпсона по u = √a для плоской модели."""
    if not (a > 0 and n > 0 and n % 2 == 0 and 0 <= radiation <= 1 - OMEGA_M):
        raise ValueError("Нужны a > 0, чётное n > 0 и 0 ≤ Ωr ≤ 1 − Ωm")
    vacuum = 1 - OMEGA_M - radiation

    def integrand(u):
        return 2 * u**3 / sqrt(radiation + OMEGA_M * u**2 + vacuum * u**8)

    step = sqrt(a) / n
    # При u → 0 подынтегральное выражение стремится к нулю даже без излучения.
    interior = fsum((4 if i % 2 else 2) * integrand(i * step) for i in range(1, n))
    return HUBBLE_TIME_GYR * step * (interior + integrand(sqrt(a))) / 3


def epochs():
    vacuum = 1 - OMEGA_M - OMEGA_R
    previous = float("inf")
    for z in REDSHIFTS:
        a = 1 / (1 + z)
        hubble = H0 * sqrt(OMEGA_R / a**4 + OMEGA_M / a**3 + vacuum)
        coarse, medium, age = (age_gyr(a, n) for n in (1024, 2048, 4096))
        delta = abs(age - medium)
        if not (0 < age < previous and delta <= abs(medium - coarse) < 1e-9):
            raise ArithmeticError(f"Ошибка порядка эпох или сходимости при z = {z}")
        previous = age

        # Независимый контроль по точному решению для пыли и Λ без излучения.
        omega_l = 1 - OMEGA_M
        exact = (2 * HUBBLE_TIME_GYR / (3 * sqrt(omega_l))
                 * asinh(sqrt(omega_l / OMEGA_M) * a**1.5))
        if not isclose(age_gyr(a, radiation=0), exact, rel_tol=1e-12):
            raise ArithmeticError(f"Расхождение с аналитическим решением при z = {z}")
        yield z, a, age, hubble, delta


def compactness_report():
    for name, mass, radius in (("Земля", EARTH_KG, 6.3781e6), ("Солнце", SUN_KG, 6.957e8)):
        rs = 2 * G * mass / C**2
        print(f"{name}  R_s = {rs:.7g} м  C = {rs/radius:.7g}")
    critical = C**2 / (2 * G)
    print(f"R_s = 1 м  M = {critical:.7g} кг  M/M⊕ = {critical/EARTH_KG:.5f}")


def detection_report():
    rate, detection = 1e-3, 0.01
    short_fraction, short, long = 0.99, 1_000, 1_000_000
    long_weight = (1 - short_fraction) * long
    mean_lifetime = short_fraction * short + long_weight
    expected = rate * detection * mean_lifetime
    # Та же интенсивность при единственной долгой фазе и меньшей частоте появления.
    alternative_rate = rate * mean_lifetime / long
    if not isclose(expected, alternative_rate * detection * long, rel_tol=1e-14):
        raise ArithmeticError("В двух сценариях должны совпадать средние числа обнаружений")
    print(f"⟨L⟩ = {mean_lifetime:.0f} лет  доля долгой фазы = {long_weight/mean_lifetime:.2%}")
    print(f"Γ′ = {alternative_rate:.6g} год⁻¹  λ = {expected:.6g}  P(0) = {exp(-expected):.6f}")


def main():
    rows = list(epochs())
    output = Path(__file__).resolve().parents[1] / "data" / "baseline.csv"
    output.parent.mkdir(exist_ok=True)
    with output.open("w", encoding="utf-8", newline="") as file:
        writer = csv.writer(file, lineterminator="\n")
        writer.writerow(("z", "a", "age_gyr", "H_km_s_Mpc", "delta_gyr"))
        for z, a, age, hubble, delta in rows:
            writer.writerow((z, f"{a:.13g}", f"{age:.13g}", f"{hubble:.13g}", f"{delta:.2g}"))
    print(f"t₀ = {rows[0][2]:.12f} млрд лет  max |Δt| = {max(r[-1] for r in rows):.3g} млрд лет")
    compactness_report()
    detection_report()


if __name__ == "__main__":
    main()
