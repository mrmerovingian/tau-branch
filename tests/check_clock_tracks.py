"""Audit clock_sweep CSVs and independently check vacuum tracks (stdlib only).

Run with python3 -B tests/check_clock_tracks.py.  Coarse tracks are not stored:
we check their reported convergence, not a fresh run of the evolution code.
The shadow calculation is a floating-point cross-check of check_clock_shadow.py.
"""
import csv
from math import exp, fsum, isclose, isfinite, log, sqrt
from pathlib import Path

DATA = Path(__file__).resolve().parents[1] / 'data'
AMPS = (0, .005, .01, .02, .04, .06, .065, .08, .1, .105)
WINDOW = {'in': (.39549003100517, .42564941378377),
          'out': (4.58994556542981, 5.00495552589531)}
RES = (256, 512, 1024, 2048)
CASES = {(d, p, a) for d in WINDOW for p in ('single', 'same', 'flip')
         for a in (AMPS if p == 'single' else (.01, .04))}
DCH = ['change_phi', 'change_r', 'change_x']
DIAG = ['focus', 'alternate', 'iteration', 'mass_error']


def read(kind):
    tracks = kind == 'tracks'
    columns = ('i tau L R r x0 phi_over_A r_L r_R dR_dtau'.split() if tracks
               else ['first_x', 'last_x', 'mean', 'peak'] + DCH)
    result = {key: {} for key in CASES}
    with (DATA / ('clock-' + kind + '.csv')).open(newline='') as f:
        reader = csv.DictReader(f)
        assert reader.fieldnames == ['direction', 'profile', 'A', 'N'] + columns + DIAG
        for row in reader:
            key = row['direction'], row['profile'], float(row['A'])
            n = int(row['N'])
            j = int(row['i']) if tracks else n
            assert key in result and j not in result[key] and None not in row, (key, j)
            assert n == RES[-1] if tracks else n in RES
            omit = DCH if n == RES[0] else []
            assert all(row[k] == '' for k in omit)
            values = {k: float(row[k]) for k in columns + DIAG if k not in omit}
            assert all(map(isfinite, values.values())), (key, j)
            result[key][j] = values
    indices = range(257) if tracks else RES
    for key, rows in result.items():
        assert set(rows) == set(indices), key
    return {key: [rows[i] for i in indices] for key, rows in result.items()}


def check_grid(key, grids, rows):
    # Simpson mean and max(abs) use printed values on the finest mesh.
    last = grids[-1]
    assert (last['first_x'], last['last_x']) == (rows[0]['x0'], rows[-1]['x0'])
    average = fsum(r['phi_over_A']*(1 if i in (0, 256) else 2 + 2*(i % 2))
                   for i, r in enumerate(rows)) / 768
    assert isclose(last['mean'], average, rel_tol=6e-12)
    assert isclose(last['peak'], max(abs(r['phi_over_A']) for r in rows), rel_tol=6e-12)
    assert all(r[k] == last[k] for k in DIAG for r in rows)
    d, profile, a = key
    missed = d == 'out' and profile == 'single' and a >= .065
    for j, g in enumerate(grids):
        # The coarsest interpolation leaks 3.3e-21 at A=.065 just before the front.
        assert (g['peak'] < 1e-18) == missed and abs(g['mean']) <= g['peak'] < 1.42
        if not missed:
            assert (g['mean'] < 0) == (d == 'out' and profile == 'flip')
        elif j:
            assert g['peak'] == 0
        assert 0 <= g['iteration'] <= 2.01e-13 and 0 <= g['mass_error'] < 5e-14
        assert 0 <= g['focus'] < .00011 and 0 <= g['alternate'] < .0051
        if not j:
            continue
        old = grids[j-1]
        # Differences of extrema and weighted means cannot exceed the sup gap.
        assert all(abs(g[k] - old[k]) <= g['change_phi'] + 1.1e-11 for k in ('mean', 'peak'))
        assert all(abs(g[k] - old[k]) <= g['change_x'] + 2e-14 for k in ('first_x', 'last_x'))
        assert (g['change_phi'] < 1e-18) == missed and g['change_phi'] >= 0
        assert g['change_r'] > 0 and g['change_x'] > 0
        for k in ['focus', 'alternate'] + (DCH if j > 1 else []):
            assert 3.5*g[k] <= old[k] + 1e-12, (key, RES[j], k)
    for k, cap in zip(DCH + DIAG[:2], (1.41e-4, 9.2e-9, 7.4e-9, 2.2e-7, 1.05e-5)):
        assert last[k] < cap, (key, k)


def check_clock(key, rows):
    d, _, _ = key
    lo, hi = WINDOW[d]
    dt = (hi - lo) / 256
    sense = 1 if d == 'out' else -1
    for i, row in enumerate(rows):
        assert abs(row['tau'] - (lo + i*dt)) < 1e-12
        assert row['L'] > 0 and row['R'] > 0 and row['dR_dtau'] > 0
        assert sense*row['r_L'] > 0 and sense*row['r_R'] > 0
        assert .96 < row['r'] < 1 if d == 'in' else 2.6 < row['r'] < 5.4
        if row['x0'] * sense > .102:
            assert row['phi_over_A'] == 0
        if i:
            old = rows[i-1]
            assert row['L'] > old['L'] and row['R'] > old['R']
            assert sense*(row['r'] - old['r']) > 0 and sense*(row['x0'] - old['x0']) < 0
        if 2 <= i <= 254:
            def slope(k):
                return (8*(rows[i+1][k] - rows[i-1][k]) +
                        rows[i-2][k] - rows[i+2][k])/(12*dt)
            # The stored radial derivatives are interpolated separately.
            assert abs(slope('R') - row['dR_dtau']) < 2e-8, (key, i)
            dr = row['r_L']*slope('L') + row['r_R']*row['dR_dtau']
            assert abs(slope('r') - dr) < 1.5e-6, (key, i)


def integral(f, b, n=128):
    h = b / n
    return h / 3 * (f(0.) + f(b) + fsum((2 + 2*(i%2))*f(i*h) for i in range(1, n)))


def inverse(f, y, lo, hi):
    for _ in range(56):
        mid = (lo + hi) / 2
        if f(mid) < y:
            lo = mid
        else:
            hi = mid
    return (lo + hi) / 2


def initial_x(r):
    return 1.75*log(2*(r-1)) - 2.8*log(2*(2-r)) + 1.05*log((r+3)/4.5)


def moments():
    # Independent quadrature of the two moments of the initial bump.
    return [2 * integral(lambda t: exp(-k*t*t/(1-t*t)) if t < 1 else 0., 1., 1024)
            for k in (1, 2)]


def vacuum(a, rows, I, J):
    # Exterior domain ahead of the first front.  The null
    # coordinate is normalized by x_M(infinity)=0 on both sides of c.
    mass = 3/7 + 10*a*a*J/I**2
    f = lambda r: 1 - 2*mass/r - r*r/7
    b = inverse(f, 0., 1., sqrt(7/3))
    c = inverse(lambda r: -f(r), 0., sqrt(7/3), 2.)
    edge = inverse(initial_x, .1, 1., 2.)
    assert b < edge < c
    def tortoise(r):
        return fsum(log(abs(r-z))/(1/z-3*z/7) for z in (b, c, -b-c))
    eta = (14*log(3) - 19*log(2))/16
    time = -2*eta/(3*c/7-1/c)
    gap = tortoise(edge) + time
    def lapse(y):
        r = c + y*y
        return 2*sqrt(7*r/((r-b)*(r+b+c)))
    for row in rows:
        r = row['r']
        assert r > c and row['x0'] > .1 and gap < tortoise(r)
        x_start = inverse(initial_x, row['x0'], 1., 2.)
        assert edge < x_start < c
        # In the E=0 proper-time integral set r=c+y^2 to remove the root.
        assert abs(integral(lapse, sqrt(r-c)) - row['tau']) < 2e-9
        assert abs(tortoise(x_start) + time - tortoise(r)) < 2e-9
    return gap


def main():
    tracks, grids = read('tracks'), read('grids')
    for key, rows in tracks.items():
        check_grid(key, grids[key], rows)
        check_clock(key, rows)
    for d in WINDOW:
        for a in (.01, .04):
            # The nearer half-pulse agrees inside and flips outside. Until
            # the far half arrives the metric is the same for both signs.
            sign = 1 if d == 'in' else -1
            pre = [(u, v) for u, v in zip(tracks[d, 'same', a], tracks[d, 'flip', a])
                   if sign*u['x0'] < -.002]
            assert len(pre) > 20
            for u, v in pre:
                assert abs(u['r'] - v['r']) < 1e-10
                assert abs(u['phi_over_A'] - sign*v['phi_over_A']) < 1e-10
    I, J = moments()
    gaps = {a: vacuum(a, tracks['out', 'single', a], I, J) for a in AMPS if a >= .065}
    # Both fixed windows miss the front. Only the larger of these last two
    # amplitudes casts a permanent shadow at the chosen exterior clock.
    assert .7310696274 < gaps[.1] < .7310696277
    assert -.7328404476 < gaps[.105] < -.7328404471
    assert vacuum(.103424288620, [], I, J) > 0 > vacuum(.103424288621, [], I, J)
    print('OK: 28 x 257 readings, 112 grid summaries, 4 vacuum trajectories.')
    print('Finest-grid maximum changes (phi/A, r, x0):',
          *(max(rows[-1][k] for rows in grids.values()) for k in DCH))
    print('Shadow gaps at 0.100 and 0.105:', gaps[.1], gaps[.105])


if __name__ == '__main__':
    main()
