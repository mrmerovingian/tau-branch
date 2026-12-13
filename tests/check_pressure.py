"""Independent quadratures, trapped surfaces and the post-horizon controls."""
import csv
import math
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/'analysis'))
from pressure import (ENERGY, G_REF, K, M0, POWERS, R_START, VA, WIDTH,
                      horizons, incident, metric, run)


def table(name):
    with (ROOT/'data'/f'{name}.csv').open() as stream:
        return [{k: float(v) if v else None for k, v in row.items()}
                for row in csv.DictReader(stream)]


def simpson(values, length):
    n = len(values)-1
    assert n > 0 and n % 2 == 0
    return (length/(3*n)) * (values[0] + values[-1] +
                              4*sum(values[1::2]) + 2*sum(values[2:-1:2]))


def proper_time(s):
    # Quadrature of dA/sqrt(1-f) with A=1+(R_START-1)*u^2.
    d = R_START-1
    def dt(u):
        if u == 0:
            return 2*math.sqrt(d/(K*s))
        a = d*u*u
        return 2*d*u*math.sqrt((1+a)/(-K*math.expm1(-s*math.log1p(a))))
    return simpson([dt(i/1024) for i in range(1025)], 1.)


def geometry(s, row):
    assert abs(proper_time(s)-row['bounce_time']) < 2e-11
    assert abs(row['bounce_A']-1) < 2e-11
    assert row['bounce_residual'] < 1e-10
    assert row['tail_residual'] < 1e-11
    assert abs(row['f_min'] - (1-K/row['kappa_crit'])) < 1e-11
    if s == 2:
        assert row['kappa_crit'] > K and row['f_min_final'] > .18
        assert all(row[k] is None for k in ('inner', 'outer', 'g0', 'yc', 'gc', 'exit_v'))
    else:
        assert row['kappa_crit'] < K and row['f_min_final'] < row['f_min'] < 0
        assert 1 < row['yc'] < row['inner'] < row['outer'] < K
        assert abs(metric(s, row['outer'], M0)) < 2e-11
        for r, g, m in ((row['inner'], row['g0'], M0),
                        (row['yc'], row['gc'], M0+ENERGY)):
            assert abs(metric(s, r, m)) < 2e-11
            assert abs((s*K/r**(1+s)-1)/(2*r) - g) < 2e-10


def check_path(s, path, summary):
    assert path[0]['v'] < 1.e-10
    assert all(a['v'] < b['v'] and a['tau'] < b['tau'] and
               a['Gamma'] >= b['Gamma'] and a['mass'] <= b['mass']
               for a, b in zip(path, path[1:]))
    for r in path:
        y, b, gamma = r['radius'], r['b'], r['Gamma']
        assert b > 0 and gamma >= -1e-12
        assert abs(metric(s, y, r['mass'])-b*(2*gamma-b)) < 1e-10
        assert math.isclose(r['I'], 2*r['L']/(y*b)**2, rel_tol=5e-11)
        if s == 2:
            assert b >= summary['f_min_final']/2 and gamma >= math.sqrt(summary['f_min_final'])
        if s == 3 and r['x'] <= 0:
            assert abs(y**3 - (1+2.25*K*r['tau']**2)) < 2e-10
    end = path[-1]
    assert end['v'] == summary['v_end'] and end['Gamma'] == summary['gamma_end']
    if s != 2:
        assert abs(end['Gamma']) < 1e-11 and summary['exit_v'] == end['v']
    if s == 3:
        base = next(r for r in table('tails') if r['k'] == -4 and r['energy'] == ENERGY)
        assert abs(base['exit_x']-end['x']) < 1.e-5
        start = next(r for r in path if r['x'] == 0)
        assert abs(start['V'] - 1.52) < 1.e-11 and start['v'] == VA


def check_extensions(s, rows):
    if s == 2:
        assert not rows
        return
    static = [r for r in rows if r['amplitude'] == 0]
    pulse = [r for r in rows if r['amplitude'] == .2]
    assert len(static) == len(pulse) == 41
    assert all(static[0][k] == pulse[0][k] for k in static[0] if k != 'amplitude')
    assert all(r['Gamma'] == 1 and r['mass'] == M0 and r['I'] == 0 for r in static)
    assert pulse[20]['I'] > .16 and pulse[-1]['F'] == 0
    assert pulse[-1]['radius'] < static[-1]['radius']-2e-4
    assert pulse[-1]['m_ms'] < static[-1]['m_ms']
    for r in rows:
        assert abs(r['constraint']) < 1e-12 and r['Gamma'] > .99
        assert r['b'] < 0 or r['time'] == 0
        assert abs(1-2*r['m_ms']/r['radius']-r['b']*(2*r['speed']+r['b'])) < 2e-11
    dg = simpson([-r['F']/r['radius'] for r in pulse], WIDTH)
    dm = simpson([r['F']*r['b'] for r in pulse], WIDTH)
    assert abs(1+dg-pulse[-1]['Gamma']) < 1.e-9
    assert abs(M0+dm-pulse[-1]['mass']) < 6.e-11


def check():
    # For s=1 the two roots are the Reissner–Nordström formula.
    _, rm, rp, _ = horizons(1, 2.)
    assert abs(rm-(2-math.sqrt(4-K))) < 2e-15
    assert abs(rp-(2+math.sqrt(4-K))) < 2e-15
    dm = simpson([incident(12*i/4096)[1] for i in range(4097)], 12/G_REF)
    assert abs(dm - (incident(12)[0]-M0)) < 1e-14
    summary = table('pressure')
    paths = table('pressure-paths')
    extensions = table('pressure-extensions')
    assert tuple(r['s'] for r in summary) == POWERS == (2, 3, 4, 6)
    for row in summary:
        s = int(row['s'])
        p = [r for r in paths if r['s'] == s]
        e = [r for r in extensions if r['s'] == s]
        geometry(s, row)
        check_path(s, p, row)
        check_extensions(s, e)
        fine, q, f = run(s, 8192)
        assert len(q) == len(p) and len(f) == len(e)
        for small, large in zip([row]+p+e, [fine]+q+f):
            assert small.keys() == large.keys()
            for k in small:
                if small[k] is None:
                    assert large[k] is None
                else:
                    assert math.isclose(small[k], large[k], rel_tol=1e-9, abs_tol=1e-10), (s, k)
    print('Проверены четыре закона давления, три потери ветви и шесть локальных продолжений.')


if __name__ == '__main__':
    check()
