"""Rational checks of the post-capture estimates for two neutral fields."""
import csv
from fractions import Fraction as F
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]


def band():
    """Reconstruct the invariant on each interval, not on the hull of the band."""
    with (ROOT/'data'/'charge-band.csv').open() as stream:
        records = [{key: F(v) for key, v in row.items()} for row in csv.DictReader(stream)]
    left = F('-.50')
    for r in records:
        assert left == r['b0'] < r['b1']
        left = r['b1']
        assert F('.70') < r['w_min'] < r['w_max'] < F('.78')
        assert F('.78') < r['g_min'] < r['g_max'] < F('1.11')
        assert r['U_min'] > F('2.30') and r['P_max'] < 4
        assert r['phi_max'] < F('.92') and r['tau_max'] < F('.561')
        assert r['N_max'] < F('4.5') and r['H_max'] < F('.0007')
        u = r['U_min']
        assert 1+r['N_max']+3*r['H_max']-u*u/2-F('.47')*u < F('-.04')
    assert left == F('.02')
    # At first contact, U >= U_min. Verify the strict signs in its evolution.
    u, k = F('1.02'), F('.47')
    assert (u+k)**2 < k*k+2
    assert u*u/2 > F('.52') and 2-4*F('.52') < 0
    assert (F('.71')+k)**2 < 3 and F('.71')**2 > F('.50')
    assert (F('1.675')+k)**2 < k*k+F('4.4') and F('1.675')**2/2 > F('1.4')
    assert u/(u+k) > F('.684')
    gamma = F('1.52')
    assert F('.684')*3 > 1 and F('.684')+F('.999') > F('1.68')
    assert 2*F('.002')*F('4.5') <= F('.018')
    assert F('.4')*F('.1') > F('.018')
    assert F('4.1')/F('.4') == F('10.25')
    assert F('.002')**2*(3+F('10.25')**2) < F('.001')
    # Second endpoint uses the separate checks in charge_bounds.early_original.
    assert 1+F('2.89')+3*F('.00041')-F('2.39')**2/2-k*F('2.39') < 0
    p, L = 1/gamma-F('.5'), F('1.68')/gamma
    for limits in [('.78', '.78', '4.5', '.8832', '.4714', '1.1521', '1.8', '1.25'),
                   ('.721', '1.056', '2.89', '.8492', '.5882', '1.2046', '1.404', '1.153')]:
        b, h, n, b_root, left_root, right_root, end, total = map(F, limits)
        assert b < b_root**2 and left_root**2 < 1/n and right_root**2 < 1/n+L
        assert F('.55')+b/(F('.8')*h) <= end and F('.20')+2*end < 4
        assert F('.561')+2*b_root*(1-p/3)/(gamma*(left_root+right_root)) < total
    print('Проверено подынтервалов начальной скорости', len(records))


def check():
    # Check the interface against the exported enclosures, with no floating point.
    with (ROOT/'data'/'charge-bounds.csv').open() as stream:
        row = {k: F(v) for k, v in list(csv.DictReader(stream))[-1].items()}
    assert row['t'] == F('.90') and row['tau_hi'] < F('.733')
    for name, lo, hi in [('w', '.41', '.45'), ('g', '-1.18', '-1.06'),
                         ('Xr', '1.54', '3.21'), ('minusP1', '2.16', '3'),
                         ('phi', '0', '1.8'), ('absP', '0', '2.90')]:
        assert F(lo) < row[name+'_lo'] <= row[name+'_hi'] < F(hi)

    c, u, lower = map(F, ('.3164', '2.16', '1.7655'))
    a, b, m, M = map(F, ('.41', '.45', '1.5395', '3.21'))
    beta, upper = F('2.558'), F('5.211')
    q2, R2, d = F('.0001'), F('.000004'), F('.99997')
    # Invariant region and growth exponent.
    assert 1+1/F('1.54')-u*u/2+c*u < 0
    assert lower > c and (lower-c)**2 < 2+c*c
    assert 1+lower**2/2 > beta > 2
    assert F('1.54')-q2/(a*(beta-2)) > m
    assert 1+F('2.902')**2/2 < upper
    assert M+1/upper < F('3.402') and q2/(a*m) < F('.000159')

    # s0 = log(b/a)/2 < .047 by a lower bound for exp(.094).
    gap = F('.047')
    assert b/a < 1+2*gap+2*gap**2
    assert (gap+1/beta)/m < F('.286')
    assert q2*(gap+1/(beta-2))/(a*m) < F('.000292')
    # Bootstrap W0 < 3e-5, with |P| < 2.902 and e > 2.7.
    assert (2*F('.002'))**2*b < F('.003')**2
    assert (F('2.9')+F('.003')*F('.286'))/(1-F('.000292')) < F('2.902')
    assert R2*b*(3+(F('1.8')+F('2.902')/F('2.7'))**2) < 1-d

    # Bounds for h = -D w. For 0<=z<=.26, (1+z)^(1/d) <= 1+1.001z.
    assert d/(m*beta) < F('.26')
    assert 1/d/(1-(1/d-1)*F('.26')) < F('1.001')
    assert F('1.001')*d/(m*beta) < F('.255')
    assert 1/(M*upper) < F('.06')
    assert 1-(1-d)*F('1.06') > F('.99996')
    assert F('.99996')/(M*upper) > F('.059')
    assert F('1.06')*(1-F('.000292')) > F('1.0596')
    assert F('1.18')*F('1.255') < F('1.481')

    # Conformal time. Jensen's inequality on [0,a] gives the lower bound.
    assert 1-beta/2*(1-a/b) > F('.88')
    tmin = F('.90')+a/(F('1.18')*(1+F('.255')*(1-F('.88')/(1+beta/2))))
    tmax = F('.90')+(b-a+a*(1-F('.059')/F('1.059')*(1-1/F('3.6'))))/F('1.0596')
    assert 1+upper/2 > F('3.6')
    assert F('1.20') < tmin < tmax < F('1.31')
    assert (F('1.481')-F('1.0596'))/(F('1.481')+F('1.0596')) < F('.166')
    assert F('.20')+2*F('1.31') < 4
    # Upper bound on proper time after t=.90 via the secant of (1+u)^(-1/2).
    assert d/(m*beta) > F('.253') and F('.8934')**2*F('1.253') > 1
    assert b/m < F('.54066')**2
    k = 1+beta/2
    proper = F('.54066')/k*(1-F('.1066')*beta/(k+beta))
    assert proper < F('.224') and F('.733')+proper < F('.957')
    print('Проверены коэффициенты и пределы. Время конца от',
          format(float(tmin), '.8f'), 'до', format(float(tmax), '.8f'),
          'верхняя оценка оставшегося собственного времени', format(float(proper), '.8f'))


if __name__ == '__main__':
    check()
    band()
