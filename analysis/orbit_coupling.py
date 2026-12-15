"""Gaia BH3. Intrinsic secular scales under four response laws, not a fit."""

import csv
from math import pi, sqrt
from pathlib import Path
from statistics import NormalDist

YEAR = 365.25 * 86400
PC_M = 149597870700 * 648000 / pi
LIGHT = 299792458
H0 = 67400 * YEAR / (1e6 * PC_M)

# Gaia Collaboration (2026), arXiv:2612.04279, Table 1, Gaia BH3.
M, STAR = 31.11, 0.81
PERIOD_D, ANGLE_MAS, PARALLAX_MAS = 4399.63, 28.15, 1.715
ECC = .7393
# Gaia Collaboration (2024), arXiv:2404.10486, Table 2, combined solution.
# Only for the sizes of the two kinematic terms, not a joint orbit fit.
PM_A, PM_D, RV_KMS = -28.317, -155.221, -357.31


def rows():
    distance = 1000 * PC_M / PARALLAX_MAS
    mu2 = (PM_A**2 + PM_D**2) * (pi / (648000000 * YEAR))**2
    shk = mu2 * distance * YEAR / LIGHT
    perspective = -RV_KMS * 1000 * YEAR / distance
    x = M / (M + STAR)
    for j in range(41):
        k = j / 10
        for mode, xi in (("J", x-1), ("h", 0.), ("fixed", 2*x/3),
                         ("minimax", (4*x-1)/5)):
            period = (3*xi - 2*x) * k * H0
            axis = (2*xi + 1 - 2*x) * k * H0
            yield dict(k=k, mode=mode, xi=xi, period_rate=period,
                       axis_rate=axis, mass_rate=(3-2*x)*k*H0,
                       pdot_syr=period*PERIOD_D*86400, alpha_nasyr=axis*ANGLE_MAS*1e6,
                       shk_syr=shk*PERIOD_D*86400,
                       perspective_nasyr=perspective*ANGLE_MAS*1e6)


def spans():
    """Intrinsic, first-order ceiling after fitting the affine ephemeris."""
    speed = 2*pi / (PERIOD_D*86400) * sqrt((1+ECC)/(1-ECC))
    for row in rows():
        for years in (10, 30):
            elapsed = abs(row["period_rate"]) * years**2 * YEAR
            peak, rms = elapsed/16, elapsed/(12*sqrt(5))
            size = abs(row["alpha_nasyr"]) * (1+ECC) * years/2
            phase = ANGLE_MAS*1e6 * speed * peak
            yield dict(k=row["k"], mode=row["mode"], years=years,
                       peak_s=peak, rms_s=rms, phase_nas=phase, size_nas=size,
                       bound_nas=phase+size, noise95_nas=(phase+size)/(2*NormalDist().inv_cdf(.95)))


def save(name, source):
    table = list(source)
    path = Path(__file__).resolve().parents[1] / "data" / name
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=table[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(table)
    print(path.name, len(table))


if __name__ == "__main__":
    save("orbit-coupling.csv", rows())
    save("orbit-coupling-span.csv", spans())
