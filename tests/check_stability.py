"""Строгие оценки в усреднённой модели и отдельные проверки численного решения."""
import csv
import sys
from fractions import Fraction as F
from math import factorial, isclose

from check_bit import ROOT, K, D as WIDTH, root_interval

sys.path.insert(0, str(ROOT/'analysis'))
import stability as s

E = F(1, 100000)
B = 1 + F(4, 10**6)
L1, L2, L3 = F('2.18'), F('21.1'), F(507)


def derivatives():
    # P_2, P_3, P_4 из notes/energy.md, коэффициенты по возрастанию степени.
    polynomials = [
        ([3, -6, 2], [633975, 2366025]),
        ([-6, 21, -14, 2], [373968, 1594296, 5031736]),
        ([-30, 195, -348, 232, -56, 4], [243423, 819384, 1300187, 3597139, 8039867])]
    for j, (coeff, roots) in enumerate(polynomials):
        assert len(roots) == len(coeff)-1
        def value(t):
            return sum(c*t**i for i, c in enumerate(coeff))
        for r in roots:
            lo, hi = F(r-1, 10**6), F(r+1, 10**6)
            assert value(lo)*value(hi) < 0
            if lo < 1:
                continue
            z = root_interval(1-1/hi, 2)[1]
            f = 1/sum((lo-1)**k/factorial(k) for k in range(31))
            terms = ([0, 0, 2], [0, 0, 6, -12, 4], [0, 0, 0, 24, -84, 56, -8])[j]
            bound = max(abs(sum(c*(a if c < 0 else b)**i for i, c in enumerate(terms)))
                        for a, b in [(lo, hi), (hi, lo)])
            assert f*bound*(1 if j == 1 else z) < (L1, L2, L3)[j]


def time_bounds(y, n=256):
    # Диапазоны каждого множителя с округлением квадратного корня наружу.
    lower = upper = 0
    lstep = root_interval(y-B, 2)[0]/n
    hstep = root_interval(y-1, 2)[1]/n
    def square(t, b, e):
        return K*(t+e)*((t+b)*(t*t+b*b)-1)
    for i in range(n):
        lo = 1+(i*lstep)**2
        hi = B+((i+1)*hstep)**2
        lower += 2*lo*lo*lstep/root_interval(square(hi, B, E), 2)[1]
        upper += 2*hi*hi*hstep/root_interval(square(lo, 1, 0), 2)[0]
    print('η при y =', float(y), 'в', float(lower), float(upper))
    return lower, upper


def theorem():
    derivatives()
    assert B**4-B > E
    def bounds(y):
        assert y > B
        return (1-K*(1/y+E/y**2)*(1-1/y**3), 1-K/y*(1-1/y**3-E/y**4))
    assert bounds(F('1.58'))[1] < 0 < bounds(F('1.7'))[0]
    assert time_bounds(F('1.7'))[1] < F('.84')
    assert time_bounds(F(2))[1] < 1-WIDTH
    assert time_bounds(F('2.4'))[0] > 1+WIDTH
    # π < 355/113, I ≤ 2 L1² достаточно для малых амплитуд.
    pi_high = F(355, 113)
    d = 8*pi_high/(3*K*WIDTH**4)*(F(13, 6)*L2**2 + F(4, 3)*L1*L3)
    a_min, a_max = F(404, 10**9), F(1633, 10**9)
    assert d*a_max**2 < F(1, 100)
    e_small = F(8, 10**9)
    assert 8*pi_high*2*L1**2/(K*WIDTH)*a_max**2 < e_small < E
    # f убывает с e, а 2g растёт с e и убывает с y на этом интервале.
    l, r = F('1.50435860'), F('1.50435863')
    def metric(y, e):
        return 1-K*(1/y+e/y**2)*(1-1/y**3-e/y**4)
    def twice_g(y, e):
        return K*(4/y**5-1/y**2+e*(10/y**6-2/y**3)+6*e*e/y**7)
    assert 2*r+2*e_small < l**4 and r**3 < 4
    assert metric(l, e_small) > 0 > metric(r, F(0))
    assert F('.16462653') < twice_g(r, F(0)) < twice_g(l, e_small) < F('.16462662')
    m = WIDTH*F(12, 5)*K/2*(F(3, 32)+2*E/24+14*E/384+4*E**2/384)
    assert m < 1 and (1-m/(1-m))*a_min/4 > F(1, 10**7)
    assert isclose(float(m), s.scattering_norm(), rel_tol=2e-15)
    print('Включительно 4,04×10⁻⁷ … 1,633×10⁻⁶ при ν=10⁻⁷, χ=0,01.')


def simulations():
    def table(name):
        with (ROOT/'data'/name).open(encoding='utf-8') as f:
            return [{k: float(v) for k, v in d.items()} for d in csv.DictReader(f)]
    assert abs(s.I-3.026461769298335) < 1e-13
    assert abs(s.Y0-1.504358628585806) < 2e-14
    for item in table('stability.csv'):
        check = s.averaged(item['alpha'], n=512)
        for key in item:
            assert isclose(item[key], check[key], rel_tol=3e-11), key
        assert item['eta_inner'] < item['eta_outer'] < item['eta_meet'] < .88
        assert abs(s.metric(item['inner'], item['e'])) < 1e-14
    assert s.window(edge=.1, kernel=.02)[0] > s.window()[0]
    assert s.window(kernel=.5)[1] == 0
    assert s.window(noise=5e-7)[0] > s.window()[1]
    rows = table('focusing.csv')
    assert len(rows) == 50
    data = {(r['alpha'], r['sign'], r['steps']):r for r in rows}
    for (a, sign, steps), r in data.items():
        assert r['min_expansion_ratio'] > 0
        for k in ('radius_fraction', 'expansion_fraction'):
            assert r[k] == data[a, -sign, steps][k]
            if not a:
                assert r[k] == 0
            if steps >= 256:
                assert isclose(r[k], data[a, sign, 1024][k], rel_tol=1e-12)
    for r in table('shells.csv'):
        fb, y = r['F_B'], r['y']
        assert isclose(fb*r['F_A'], (fb-2*r['j_in']/y)*(fb-2*r['j_out']/y), rel_tol=1e-11)
    assert s.collision(-1e-10, 0, 1e-6)['delta_m'] == 0
    print('Корни, квадратура, знаки, сетки, отрицательные контроли и DTR проверены.')


if __name__ == '__main__':
    theorem()
    simulations()
