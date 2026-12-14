"""Независимые проверки задержки, теплового равновесия и двух опытов."""
import csv
from math import exp, fsum, isclose, log, pi
from pathlib import Path
import sys


ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/'analysis'))
import quasar as q


def two_way(r, n=2048):
    # Интегрирование ds²=0, без аналитического логарифма.
    def dt(i):
        return 1/(1-q.RS/(r+i*r/n))
    weights = ((4 if i % 2 else 2)*dt(i) for i in range(1, n))
    return 2*r/(3*n*q.C)*(dt(0)+dt(n)+fsum(weights))


def match_probability(error):
    law = [1.]+[0.]*10
    for _ in range(128):
        law = [(1-error)*p+(error*law[j-1] if j else 0.) for j, p in enumerate(law)]
    return fsum(law)


def check():
    with (ROOT/'data'/'quasar.csv').open() as source:
        data = list(csv.DictReader(source))
    cases = q.profiles()
    assert len(data) == len(cases) == 7
    assert isclose(q.SIGMA, 5.670374419e-8, rel_tol=1e-10)
    assert isclose(q.RS, 8.85975023e11, rel_tol=1e-8)
    for row, case in zip(data, cases):
        assert row['case'] == case['case']
        for key in case.keys()-{'case'}:
            assert isclose(float(row[key]), case[key], rel_tol=1e-13)
        r = case['inner_pc']*q.PC
        dt = case['dt_s']
        assert dt > 2*r/q.C and isclose(dt, two_way(r), rel_tol=1e-13)
        assert isclose((case['inner_proper_s']/dt)**2, 1-q.RS/r)
        t = case['equilibrium_K']
        assert isclose(16*pi*q.SIGMA*r*(r-q.RS)*t**4, q.L)
        assert isclose(case['reset_bound_per_s']*q.KB*t*log(2), .01*case['flux_W_m2'])
    limit = cases[4]
    assert isclose(limit['equilibrium_K'], 300)
    assert 21.32 < limit['inner_pc'] < 21.34 and 139.1 < limit['dt_years'] < 139.2
    duration, photons, error = q.local_link()
    assert 14 < duration*1e6 < 14.01 and 78 < photons < 78.1
    no_a, no_b = exp(-photons-1e-6), exp(-1e-6)
    wrong = no_a*(1-no_b)
    tie = no_a*no_b+(1-no_a)*(1-no_b)
    assert isclose(error, wrong+.5*tie, rel_tol=1e-9)
    eirp, p0, power = q.beacon()
    assert 6.85e25 < eirp < 6.86e25
    assert isclose(p0, match_probability(.5), rel_tol=1e-14)
    assert isclose(power, match_probability(.05), rel_tol=1e-14)
    print('Проверены семь масштабов, локальная связь и тест радиомаяка.')


if __name__ == '__main__':
    check()
