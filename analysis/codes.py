"""Single-use binary codes in the auxiliary conformal Fock space. See notes/codes.md."""
import csv
import math
from pathlib import Path

from coherent import MASS, SIZE2, SCHUR, quad, slope

DATA = Path(__file__).resolve().parents[1] / "data"
DELTA = 0.04
ALPHA = 1e-6
WINDOW = 0.113703  # strict upper bound proved in notes/window-bound.md
TARGET = 0.95
PHASE95 = 0.5 - math.sqrt(TARGET * (1 - TARGET))
DUAL95 = 2 * TARGET - 1


def limits(n, eta):
    """Bounds for mean budget n, then for phase-averaged codes with two budgets."""
    if not (math.isfinite(n) and n >= 0 and 0 <= eta <= 1):
        raise ValueError("invalid mean occupation or transmissivity")
    m = eta * n
    x = min(m, 0.5)
    return dict(upper=0.5 + math.sqrt(x * (1-x)),
                number_mean=0.5 + x, number_equal=0.5 + 0.5*min(m, 1.))


def examples(n, eta):
    """Attained success for four codes of equal mean occupation, pure loss only."""
    if not (0 <= n <= 1 and 0 <= eta <= 1):
        raise ValueError("codes restricted to occupation in [0,1]")
    gain = math.sqrt(eta * n * (1-n))
    return dict(phase=0.5 + gain, phase_half=0.5 + 0.5*gain,
                coherent=0.5 + 0.5*math.sqrt(-math.expm1(-4*eta*n)),
                dual=0.5 + 0.5*eta*n)


def parameters():
    # The reference for J is the real-space calculation, not the Fourier one.
    with (DATA / "coherent-check.csv").open(encoding="utf8") as stream:
        J = float(list(csv.DictReader(stream))[-1]["J_real"])
    I = math.fsum(weight * slope(x)**2 for x, weight in quad(-1., 1., 4096))
    omega = math.pi * I / (DELTA * J)
    ball = 2 * math.pi / 3
    return {
        "profile": (MASS / omega, omega),
        "pulse": (4 * ALPHA**2 * SIZE2 * J, omega),
        "ball": (MASS / ball, ball),
        "single": (1., omega),
        "phase95": (PHASE95, omega),
        "dual95": (DUAL95, omega),
        "window": (WINDOW, None),
        "p_space": (SCHUR * MASS, None),
    }


def rows():
    for name, (n, omega) in parameters().items():
        for i in range(101):
            eta = i/100
            row = dict(case=name, eta=eta, n=n, omega=omega,
                       energy_ratio=n * omega / MASS if omega is not None else None,
                       **limits(n, eta))
            if omega is not None:
                row.update(examples(n, eta))
            yield row


def main():
    records = list(rows())
    with (DATA / "codes.csv").open("w", newline="", encoding="utf8") as stream:
        writer = csv.DictWriter(stream, fieldnames=records[0].keys(), lineterminator="\n")
        writer.writeheader()
        for row in records:
            writer.writerow({k: format(v, ".16g") if isinstance(v, float) else v
                             for k, v in row.items()})
            if row["eta"] == 1:
                print(row["case"], "n", format(row["n"], ".10g"),
                      "upper", format(row["upper"], ".10g"),
                      "phase", row.get("phase"), "dual", row.get("dual"))


if __name__ == "__main__":
    main()
