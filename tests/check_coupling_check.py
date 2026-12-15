"""Independent Gauss quadrature in ln(1+z) and ln(L/L*), plus lookback tests."""
from math import exp, fsum, isclose, log, log1p, sqrt
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "analysis"))
import coupling_check as model


def gauss8(f, left, right, pieces=12):
    roots = ((.1834346424956498, .3626837833783620),
             (.5255324099163290, .3137066458778873),
             (.7966664774136267, .2223810344533745),
             (.9602898564975363, .1012285362903763))
    h = (right - left) / (2 * pieces)
    return h * fsum(weight * f(left + h * (2*j + 1 + sign*x))
                    for j in range(pieces) for x, weight in roots for sign in (-1, 1))


def reference(k):
    def shell(u):
        r = u - log(3)
        g1 = .3653 * exp(-.6006 * r)
        g2 = 4.9418 / (exp(-.9963 * r) + exp(1.0716 * r))
        ell_star = log(3.828e33) + log(10) * 25.9312 / (exp(-.5758*r) + exp(.4698*r))
        phi = exp(-log(10) * (3.6276 + .3444 * exp(u)))
        lum = gauss8(lambda v: 1 / (exp((g1 - 1)*v) + exp((g2 - 1)*v)),
                     log(1e45) - ell_star, log(1e47) - ell_star)
        return exp(ell_star + k*u) * phi * lum / (log(10) * sqrt(.7 + .3*exp(3*u)))
    joules = gauss8(shell, log(2), log(5)) * 1e-7 * 3.085677581491367e22 / 70000
    return joules / (1.98847e30 * 299792458**2)


def lookback(z):
    value = gauss8(lambda u: 1 / sqrt(.315*exp(3*u) + .685), 0., log1p(z))
    return value * 3.085677581491367e22 / 67400 / 3.15576e16


def check():
    coarse, fine = model.contributions(150), model.contributions(600)
    for k in (0, 1, 2, 3):
        actual = model.integral(fine, k)
        assert isclose(actual, reference(k), rel_tol=3e-11)
        assert isclose(actual, model.integral(coarse, k), rel_tol=4e-9)
    assert isclose(model.mass(fine, 0, .1), 275280.626, abs_tol=.001)
    assert isclose(model.mass(fine, 3, .3), 1813139.026, abs_tol=.001)
    for budget, limit in ((.455e6, 1.767277), (1e6, 2.477851), (1.6e6, 2.891280),
                          (1.8e6, 2.993692), (2.6e6, 3.310454), (7.4e6, 4.188368)):
        k = model.k_limit(fine, budget)
        assert abs(k - limit) < 5.1e-7
        assert isclose(reference(k) * 7 / 3, budget, rel_tol=3e-11)
        threshold = reference(3) / (reference(3) + budget)
        assert isclose(model.mass(fine, 3, threshold), budget, rel_tol=3e-11)
    assert model.mass(fine, 3, .3, .55152) < 1e6 < model.mass(fine, 3, .3, .55154)
    z, m, k, age = model.gaia()
    assert isclose(lookback(z), 12.) and isclose(m * (1 + z)**3, 35.16)
    assert isclose(2.2 * (1 + z)**k, 35.16)
    assert isclose(lookback((35.16 / 2.2)**(1/3) - 1), age)
    assert 9.5779 < age < 9.578 and .38504 < m < .38505
    print("OK: two independent quadratures, budgets, retention and Gaia BH3")


if __name__ == "__main__":
    check()
