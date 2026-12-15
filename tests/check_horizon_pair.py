"""Independent audit of the two finite-strip runs. Standard library only.

Run python3 -B tests/check_horizon_pair.py. The tail bound is analytic;
the alternate evolution and the CSV checks below are numerical diagnostics.
"""
import csv
from fractions import Fraction as Q
from math import exp, fsum, isfinite, sqrt
from pathlib import Path

DATA = Path(__file__).resolve().parents[1] / 'data'
STOP, RATE, EPS = 32, 64, .02


def bounds():
    # In the middle half of a pulse |z|<=1/2. There exp(-z^2/(1-z^2))
    # >= 1-1/3 on an interval of length 1/8. With unit area, int rho^2<=sup rho.
    width = Q(1, 8)
    rho = 1/(width*(1-Q(1, 3)))
    assert rho == 12
    # d_n=integral_n^{n+1} t^{-3/2}/2 dt. Thus d_n^2<=1/(4 n^3).
    # Bound sum n^{-3} by the first term plus the integral from 1.
    tail = (1+Q(1, 2))/4
    amp, low = Q(1, 50), Q(49, 50)
    energy = 2*amp**2*rho*(1+tail)
    assert tail == Q(3, 8) and energy == Q(132, 10000)
    # For U=h^2 in [low^2,1] the integrated exponential kernel is <=2.
    # Its Lipschitz constant is <= int_0^inf t exp(-t/2)dt/(4 low^3).
    theta = (2+low**-3)*energy
    assert 1-2*energy >= low**2 and theta < Q(41, 1000)
    # Sum n^{-3} from M by the integral from M-1, then pass from U to h.
    M = 512
    missing = 2*amp**2*rho/(8*(M-1)**2)
    error = 2*missing/((1-theta)*2*low)
    assert error == amp**2*rho/(4*low*(1-theta)*(M-1)**2)
    assert error < Q(5, 10**9)
    print(f'Rational bounds: energy <= {energy}, theta <= {float(theta):.10g}, '
          f'cutoff error in h <= {float(error):.10g}')


def read(name, columns):
    with (DATA/name).open(newline='') as file:
        reader = csv.DictReader(file)
        assert reader.fieldnames == columns.split()
        result = []
        for row in reader:
            assert None not in row
            values = {key: float(value) for key, value in row.items()}
            assert all(map(isfinite, values.values()))
            result.append(values)
        return result


def bump(z):
    return exp(-z*z/(1-z*z)) if abs(z) < 1 else 0.


def profile():
    # Composite Simpson on [-1,1] instead of the model's Gauss quadrature.
    units = 512
    q = [bump(i/(8*units)-1) for i in range(16*units+1)]
    increments = [fsum((q[i]+4*q[i+1]+q[i+2]) for i in range(j, j+units, 2))
                  /(24*units) for j in range(0, 16*units, units)]
    total = fsum(increments)
    assert 1.20 < total < 1.21
    return total, [fsum(increments[:i])/total for i in range(17)]


def check_pulses(rows, cumulative):
    def area(i):
        return cumulative[max(0, min(16, i))]

    increments = []
    for n in range(STOP):
        cell = rows[n*RATE:(n+1)*RATE+1]
        d = 1/sqrt(n)-1/sqrt(n+1) if n else -1.
        increments.append(d)
        assert abs(fsum(increments)+1/sqrt(n+1)) < 1e-14
        base = -2/sqrt(n) if n else 0.
        for i, row in enumerate(cell):
            first, second = area(i-8), area(i-40)
            assert abs(row['a_coh']-EPS*(base+d*(first+second))) < 2e-12
            assert abs(row['a_alt']-EPS*d*(first-second)) < 2e-12
        # Symmetric profiles give the exact cell means even for the
        # trapezoidal sum over a symmetric grid. Includes the preparation.
        for key, exact in [('a_coh', EPS*(base+d)), ('a_alt', EPS*d/2)]:
            value = fsum((u[key]+v[key])/2 for u, v in zip(cell, cell[1:]))/RATE
            assert abs(value-exact) < 2e-12
    for left, right in zip(rows, rows[1:]):
        # No sampling interval intersects the interiors of both pulses.
        assert abs(abs(right['a_coh']-left['a_coh']) -
                   abs(right['a_alt']-left['a_alt'])) < 2e-12


def horizon(M, area):
    # Backwards 3/8-rule RK4 for U=h^2, W=U'. This uses different variables,
    # nodes and pulse normalization from the h,P system in the generator.
    steps = 256
    dt = -1/steps
    q2 = [(EPS*8/area*bump(8*((i/(3*steps)) % .5 - .25)))**2
          for i in range(3*steps+1)]
    U, W = 1., 0.
    out = []
    for n in range(M-1, -1, -1):
        # Algebraically equal weights, rationalized to avoid cancellation.
        d2 = 1/(n*(n+1)*(sqrt(n+1)+sqrt(n))**2) if n else 1.
        for i in range(3*steps, 0, -3):
            b = W/(2*sqrt(U)) - U*d2*q2[i]
            u2, w2 = U+dt*W/3, W+dt*b/3
            b2 = w2/(2*sqrt(u2)) - u2*d2*q2[i-1]
            u3, w3 = U+dt*(w2-W/3), W+dt*(b2-b/3)
            b3 = w3/(2*sqrt(u3)) - u3*d2*q2[i-2]
            u4, w4 = U+dt*(W-w2+w3), W+dt*(b-b2+b3)
            b4 = w4/(2*sqrt(u4)) - u4*d2*q2[i-3]
            U += dt*(W+3*w2+3*w3+w4)/8
            W += dt*(b+3*b2+3*b3+b4)/8
            tick = n*steps + i//3 - 1
            if tick <= STOP*steps and tick % (steps//RATE) == 0:
                out.append((sqrt(U), (sqrt(U)-W)/2))
    assert len(out) == STOP*RATE+1
    return out[::-1]


def check_grids():
    rows = read('horizon-grids.csv', 'steps nx tail dh da dphi dtau dm radial_error')
    by_grid = {(g['steps'], g['nx'], g['tail']): g for g in rows}
    assert len(rows) == len(by_grid) == 4
    coarse, mid, cut, ref = (by_grid[n, n, m] for n, m in
                            [(128, 512), (256, 512), (512, 256), (512, 512)])
    for g in rows:
        assert 0 <= g['radial_error'] < 1e-10 and g['da'] < 1e-11
    for k, eps, trunc in [('dh', 1e-10, 1e-8), ('dphi', 1e-9, 1e-8),
                          ('dtau', 1e-9, 2e-7), ('dm', 1e-9, 1e-8)]:
        assert 0 == ref[k] <= mid[k] < coarse[k] < eps
        assert 0 <= cut[k] < trunc
    return cut['dh']


def main():
    bounds()
    rows = read('horizon-pair.csv',
                'v h a_coh a_alt phi_coh phi_alt tau_coh tau_alt m_coh m_alt')
    assert len(rows) == STOP*RATE+1
    assert all(row['v'] == i/RATE for i, row in enumerate(rows))
    area, cumulative = profile()
    check_pulses(rows, cumulative)
    grid_gap = check_grids()
    coarse, ref = horizon(256, area), horizon(512, area)
    err = max(abs(data['h']-h) for data, (h, _) in zip(rows, ref))
    gap = max(abs(h1-h2) for (h1, _), (h2, _) in zip(coarse, ref))
    assert err < 1e-10 and abs(gap-grid_gap) < 1e-10
    for i, (row, (h, mh)) in enumerate(zip(rows, ref)):
        assert .98 < row['h'] < 1
        if i:
            assert row['h'] > rows[i-1]['h']
        for tag in ('coh', 'alt'):
            assert mh-1e-10 <= row['m_'+tag] < .5
            if i:
                # m_H is nondecreasing and b>=1 in the strip. Hence
                # d tau/dv >= sqrt(1-2*m_H(v)/r_star) on each interval.
                slope = RATE*(row['tau_'+tag]-rows[i-1]['tau_'+tag])
                assert sqrt(1-2*mh/1.5)-1e-9 <= slope < .59
            else:
                assert row['tau_'+tag] == row['phi_'+tag] == 0
        if row['v'] <= .625:
            for k in ('a', 'phi', 'tau', 'm'):
                assert abs(row[k+'_coh']-row[k+'_alt']) < 1e-12
    for tag, peak, final, clock in [('coh', .02892250, -.00718484, 18.47715665),
                                    ('alt', .01402527, .000010675, 18.47708920)]:
        assert abs(max(abs(row['phi_'+tag]) for row in rows)-peak) < 1e-6
        assert abs(rows[-1]['phi_'+tag]-final) < 1e-7
        assert abs(rows[-1]['tau_'+tag]-clock) < 1e-6
    print(f'OK: {len(rows)} rows, 4 grids, independent max |delta h|={err:.3g}, '
          f'h gap from tail 256 to 512={gap:.4g}')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run without -O.')
    main()
