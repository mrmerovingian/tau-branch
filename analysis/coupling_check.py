"""Finite-band Soltan integral (Shen et al. fit B), plus a conditional Gaia BH3 check.

This is a calculation from published fits. No catalog, external library or network
connection is needed. See notes/coupling-check.md for definitions and limitations.
"""
from math import asinh, fsum, log, sinh, sqrt

MPC_KM = 3.0856775814913673e19
GYR = 365.25 * 86400 * 1e9
LSUN = 3.828e33                  # erg/s
ESUN = 1.98847e33 * 29979245800**2  # erg


def luminosity_function(z, ell):
    """dn/dlog10(L), Mpc^-3 dex^-1, L = 10**ell erg/s. Shen et al. (2020)."""
    t = (1 + z) / 3
    gamma1 = .3653 * t**(-.6006)
    gamma2 = 2 * 2.4709 / (t**(-.9963) + t**1.0716)
    l_star = LSUN * 10**(2 * 12.9656 / (t**(-.5758) + t**.4698))
    phi_star = 10**(-3.6276 - .3444 * (1 + z))
    x = 10**ell / l_star
    return phi_star / (x**gamma1 + x**gamma2)


def simpson(lo, hi, n):
    if n <= 0 or n % 2:
        raise ValueError("Simpson integration requires a positive even n")
    h = (hi - lo) / n
    for j in range(n + 1):
        yield lo + j*h, h / 3 * (1 if j in (0, n) else 4 if j % 2 else 2)


def contributions(n=600):
    """Pairs (1+z, mass-equivalent radiation in M_sun/Mpc^3) for one z slab."""
    light = [(ell, weight * 10**ell) for ell, weight in simpson(45, 47, n)]
    terms = []
    for z, weight in simpson(1, 4, n):
        u = fsum(w * luminosity_function(z, ell) for ell, w in light)
        hubble = 70 / MPC_KM * sqrt(.30 * (1 + z)**3 + .70)
        terms.append((1 + z, weight * u / (ESUN * (1 + z) * hubble)))
    return terms


def integral(terms, k):
    return fsum(w * y**k for y, w in terms)


def mass(terms, k, eta, retention=1.):
    """Present mass from this band alone. Retention acts after radiative losses."""
    if not 0 < eta < 1 or not 0 <= retention <= 1:
        raise ValueError("invalid efficiency or retention")
    return retention * (1 - eta) / eta * integral(terms, k)


def k_limit(terms, budget, eta=.30):
    lo, hi = -4., 8.
    if not mass(terms, lo, eta) <= budget <= mass(terms, hi, eta):
        raise ValueError("root outside bracket")
    for _ in range(55):
        mid = (lo + hi) / 2
        if mass(terms, mid, eta) < budget:
            lo = mid
        else:
            hi = mid
    return (lo + hi) / 2


def gaia(lookback=12., seed=2.2):
    """Conditional on a minimum BH age in Gyr. Here use the cosmology of dawn.md."""
    upper = 32.70 + 3 * .82
    factor = 2 * MPC_KM / (3 * 67.4 * GYR * sqrt(.685))
    scale = sqrt(.685 / .315)
    now = factor * asinh(scale)
    if not 0 < lookback < now or not 0 < seed < upper:
        raise ValueError("invalid age or seed mass")
    y = (scale / sinh((now - lookback) / factor))**(2/3)
    max_age = now - factor * asinh(scale * sqrt(seed / upper))
    return y - 1, upper / y**3, log(upper / seed) / log(y), max_age


if __name__ == "__main__":
    weights = contributions()
    print("k   I_k      rho(eta=.10)    rho(eta=.30) [Msun/Mpc^3]")
    for exponent in range(4):
        print(exponent, *(f"{v:.3f}" for v in (integral(weights, exponent),
              mass(weights, exponent, .10), mass(weights, exponent, .30))))
    print("budget    k_max(.30)   eta_min(3)   retention_max(3,.30)")
    i3 = integral(weights, 3)
    for rho in (.455e6, 1e6, 1.6e6, 1.8e6, 2.6e6, 7.4e6):
        print(f"{rho:.0f} {k_limit(weights, rho):.6f} {i3/(i3+rho):.6f}",
              f"{min(1., rho/mass(weights, 3, .30)):.6f}")
    print("Gaia BH3: z_min, M_birth_max(k=3), k_max, age_max(k=3) in Gyr")
    print(*(f"{value:.6f}" for value in gaia()))
