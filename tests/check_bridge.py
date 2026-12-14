"""Independent homogeneous clocks, shell identities and two-field convergence."""
import csv
import math
import os
from pathlib import Path
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'analysis'))
import bridge
import collar


def table(name):
    with (ROOT / 'data' / (name + '.csv')).open() as stream:
        rows = [{k: float(v) if v else None for k, v in r.items()}
                for r in csv.DictReader(stream)]
    assert all(x is None or math.isfinite(x) for r in rows for x in r.values())
    return rows


def close(x, y, atol=2e-11, rtol=1e-10):
    assert math.isclose(x, y, rel_tol=rtol, abs_tol=atol), (x, y)


def homogeneous(radius, orientation):
    """Independent volume time du = dτ/(a x²), regular through the turn.

    X = log(x), A = log(a). Eliminating the kinetic term via the
    Hamiltonian constraint gives X'' = A'' - exp(2A+2X).
    The last two variables integrate proper and conformal time.
    """
    d = radius**2
    rate = orientation * .02
    state = (0., 0., 0., rate, rate,
             orientation * math.sqrt(2*(1 + 3*rate**2 - 3*d)), 0., 0.)

    def rhs(z):
        X, A, phi, u, v, p, tau, null = z
        volume = math.exp(A + 2*X)
        drive = d * volume**2
        acc = (3 + phi**2) * drive
        return (u, v, p, acc - math.exp(2*(A + X)), acc,
                -2*phi*drive, volume, math.exp(2*X))

    def advance(z, h):
        # 3/8 rule, independent of the time and log-radius RK steps in bridge.py.
        k1 = rhs(z)
        k2 = rhs([x+h*a/3 for x, a in zip(z, k1)])
        k3 = rhs([x+h*(b-a/3) for x, a, b in zip(z, k1, k2)])
        k4 = rhs([x+h*(a-b+c) for x, a, b, c in zip(z, k1, k2, k3)])
        return tuple(x+h*(a+3*b+3*c+d)/8 for x, a, b, c, d in zip(z, k1, k2, k3, k4))

    def event(z, j, target, sign):
        left, right = 0., step
        for _ in range(42):
            mid = (left + right)/2
            if sign * (advance(z, mid)[j] - target) < 0:
                left = mid
            else:
                right = mid
        return advance(z, (left+right)/2)

    step = .002
    samples = {}
    peak = 0.
    for _ in range(8000):
        new = advance(state, step)
        for key, j, target, sign in [('turn', 3, 0., -1), ('trap', 7, .05, 1),
                                     ('control', 7, .28, 1), ('cut', 0, math.log(1e-4), -1)]:
            if sign*(state[j]-target) < 0 <= sign*(new[j]-target):
                samples[key] = event(state, j, target, sign)
        X, A, phi, u, v, p, _, _ = new
        lhs = math.exp(2*(A+X)) + u*u + 2*u*v
        rhs_energy = d*(3 + phi*phi)*math.exp(2*A+4*X) + p*p/2
        peak = max(peak, abs(lhs-rhs_energy))
        state = new
        if 'cut' in samples:
            assert peak < 2e-10
            return samples
    raise AssertionError('Missing cutoff in the independent evolution')


def check_layer(row, points):
    assert len(points) == 201
    radius = row['r0']
    matched, x, g = bridge.fit(row['mass'], 400)
    close(radius, matched, 0.)
    close(row['edge'], x)
    close(row['gamma'], g)
    close(row['F'], g*g - (.02*x)**2)
    assert row['F'] > .02 and row['match'] < 1e-11
    assert 1 < row['r0_over_M'] < 2
    close(radius/row['mass'], row['r0_over_M'])
    # Three independent shell integrals from the tabulated initial data.
    x0, m0 = points[0]['x'], points[0]['mass']
    close(x0, 1)
    close(m0, (1 + .02**2 - radius**2)/2)
    total = [1., 0., m0]
    slopes = []
    for i, r in enumerate(points):
        close(r['y'], i/400)
        x, g, p = r['x'], r['gamma'], r['pi_scale']
        assert x >= 1 and g >= 0 and p >= 0
        close(r['mass'], x*(1+(.02**2-radius**2)*x*x-g*g)/2)
        close(r['exp_plus'], 2*(.02 + g/x))
        close(r['exp_minus'], 2*(.02 - g/x))
        slopes.append((g, (1+3*(.02**2-radius**2)*x*x-g*g-.5*p*p*x*x)/(2*x),
                       x*x*g*p*p/4))
        if i and not i % 2:
            for j, key in enumerate(('x', 'gamma', 'mass')):
                total[j] += (slopes[i-2][j]+4*slopes[i-1][j]+slopes[i][j])/1200
                close(total[j], r[key], 3e-10)
    assert points[-1]['pi_scale'] == 0
    assert points[0]['exp_minus'] > 0 > points[-1]['exp_minus']
    close(points[-1]['mass'] * radius, row['mass'], 0.)
    close(points[-1]['x'], row['edge'])
    close(points[-1]['gamma'], row['gamma'])


def check_core(row, points):
    radius = row['r0']
    assert len(points) == 251
    assert row['max_constraint'] < 2e-12 and row['diff'] < 1e-11
    assert all(a['tau'] < b['tau'] and a['reach'] < b['reach']
               for a, b in zip(points, points[1:]))
    assert sum(a['v'] > 0 >= b['v'] for a, b in zip(points, points[1:])) == 1
    for i, r in enumerate(points):
        x, v, f = r['x'], r['v'], r['phi']
        close(r['theta'], 2*v/x)
        close(r['angular'], (1+v*v)/(x*x))
        close(r['Z'], x*(v*v-(radius*x*f)**2/3))
        assert 0 <= r['residual'] <= row['max_constraint'] + 1e-18
        if i >= 50:
            assert v < 0 and r['Z'] > 0
        if i <= 50:
            close(r['tau'], i/1000)
        elif i % 25 == 0:
            close(x, 10**(-(i-50)/50))
    last = points[-1]
    for key, column in [('tau', 'cutoff_time'), ('reach', 'null_distance'), ('a', 'scale'),
                        ('v', 'velocity'), ('phi', 'field')]:
        close(last[key], row[column])
    close(row['turn_physical'], radius*row['turn'], 0.)
    close(row['cutoff_physical'], radius*row['cutoff_time'], 0.)
    fwd = homogeneous(radius, 1)
    back = homogeneous(radius, -1)
    assert 'turn' not in back
    close(fwd['turn'][6], row['turn'])
    X, A, phi, u, _, _, tau, reach = fwd['cut']
    close(tau, row['cutoff_time'])
    close(reach, row['null_distance'])
    close(u*math.exp(-A-X), row['velocity'])
    close(math.exp(A), row['scale'])
    close(phi, row['field'])
    close(back['cut'][6], row['earlier_time'])
    close(back['cut'][7], row['earlier_distance'])
    assert max(reach, back['cut'][7]) < bridge.CAP
    return fwd


def check_runs(runs, zero_reference):
    levels = (480, 960, 1920, 3840)
    extra = (-1, .5, .1, 0)
    data = {(r['n'], r['alpha']): r for r in runs}
    assert len(data) == len(runs) == 8
    assert set(data) == {(n, 1) for n in levels} | {(1920, a) for a in extra}
    bounds = collar.proof()
    assert float(bounds['field_lower']) > .0058 and float(bounds['trap_lower']) > .00013
    for r in runs:
        assert r['max_Dw'] < -.028 and 0 <= r['constraint'] < .17
        if r['alpha']:
            assert r['phi2']/r['alpha'] >= r['min_response'] > float(bounds['field_lower'])
    ref, neg, zero = (data[1920, a] for a in (1, -1, 0))
    for key in ('min_response', 'clock', 'constraint', 'max_Dw', 'radius', 'Y1'):
        close(ref[key], neg[key])
    close(ref['phi2'], -neg['phi2'])
    assert zero['phi2'] == 0 and zero['min_response'] is None and zero['constraint'] < 1e-10
    for a, b in ((.1, .5), (.5, 1)):
        assert data[1920, a]['phi2'] < data[1920, b]['phi2']
        assert data[1920, a]['min_response'] > data[1920, b]['min_response']

    # In a homogeneous region, null time equals the conformal coordinate
    # and D_±(x²) = 2 d(log x)/du, for the volume time u used above.
    X, _, phi, _, _, _, tau, _ = zero_reference['control']
    close(math.exp(X), zero['radius'])
    close(tau, zero['clock'])
    close(phi*math.exp(X), zero['Y1'])
    close(2*zero_reference['trap'][3], zero['max_Dw'])

    mesh = [data[n, 1] for n in levels]
    assert all(a['constraint'] > b['constraint'] for a, b in zip(mesh, mesh[1:]))
    factor = mesh[0]['constraint']/mesh[-1]['constraint']
    assert factor > 100 and mesh[-1]['constraint'] < .0014
    # Compare differences without imposing an asymptotic order on the four grids.
    errors = {}
    for key, tol in {'phi2': 5e-9, 'min_response': 2.5e-7, 'clock': 2e-10,
                     'radius': 3e-11, 'Y1': 6e-10}.items():
        d = [abs(a[key]-b[key]) for a, b in zip(mesh, mesh[1:])]
        assert d[0] > d[1] > d[2] and d[2] < tol, (key, d)
        errors[key] = d[-1]
    print(f"n=1920 → 3840: Δφ₂={errors['phi2']:.4g}, Δmin={errors['min_response']:.4g}, "
          f"constraint reduction 480 → 3840: {factor:.2f}x")
    return ref


def check_traces(history, frames, ref):
    assert len(history) == 141 and len(frames) == 29*81
    for i, r in enumerate(history):
        close(r['t'], .002*i)
        if i:
            assert r['clock'] > history[i-1]['clock']
        if i >= 25:
            assert r['mean_expansion'] < 0
        if 2 <= i < len(history)-2:
            # d log(w)/dt at the receiver, from the time series alone.
            derivative = sum(c*math.log(history[i+j]['radius']**2)
                             for c, j in [(1,-2), (-8,-1), (8,1), (-1,2)])/.024
            close(derivative, r['mean_expansion'], 1e-7)
    for key in ('clock', 'phi2', 'radius'):
        close(history[-1][key], ref[key])
    close(history[-1]['phi1']*history[-1]['radius'], ref['Y1'])
    # The exact earliest front from z=-.16 reaches z=.04 at t=.20.
    # Finite differences permit a small dispersive precursor.
    echo = max(abs(r['phi2']) for r in history if r['t'] <= .2)
    assert echo < 2e-6
    window = []
    for i, r in enumerate(frames):
        t, z = divmod(i, 81)
        close(r['t'], .01*t)
        close(r['z'], -.3 + .005*z)
        w = r['radius']**2
        assert .88 < w < 1.02
        if not t:
            close(w, 1)
            close(r['expansion_max'], .04)
            close(r['phi2'], 0)
        if t >= 5:
            assert r['expansion_max']*w <= ref['max_Dw'] + 1e-9 < 0
        if z == 68:  # z = .04
            for key in ('radius', 'phi2'):
                close(r[key], history[5*t][key])
        if t >= 25 and 67 <= z <= 69:
            window.append(r['phi2'])
        if abs(r['z']+.18) >= r['t']+.045:
            assert abs(r['phi2']) < 1.e-12
    close(min(window), ref['min_response'])
    print(f"t≤.20: max |φ₂|={echo:.5g}, sampled receiver window min φ₂={min(window):.10g}")


def replay(radius, runs, history, frames):
    """Run the solver in a temporary directory, comparing stdout with the tables."""
    with tempfile.TemporaryDirectory(prefix='bridge-test-') as tmp:
        exe = Path(tmp)/'collar'
        subprocess.run([os.environ.get('CXX', 'c++'), '-std=c++17', '-O3', '-Wall', '-Wextra',
                        str(ROOT/'analysis'/'collar.cpp'), '-o', str(exe)], check=True)
        lines = []
        for r in runs:
            trace = int(r['n'] == 1920 and r['alpha'] == 1)
            lines.append(f"{int(r['n'])//12} {radius} {r['alpha']} {trace}\n")
        output = subprocess.run([str(exe)], input=''.join(lines), text=True,
                                stdout=subprocess.PIPE, check=True).stdout
    targets = {'r': (runs, 'phi2 clock min_response constraint max_Dw radius Y1'),
               't': (history, 't clock phi2 phi1 radius mean_expansion'),
               'x': (frames, 't z phi2 radius expansion_max')}
    counters = dict.fromkeys(targets, 0)
    for line in output.splitlines():
        kind, *values = line.split()
        rows, keys = targets[kind]
        row = rows[counters[kind]]
        counters[kind] += 1
        for name, value in zip(keys.split(), values, strict=True):
            if row[name] is not None:
                # Second spatial differences amplify compiler-dependent roundoff.
                close(row[name], float(value), 1e-6 if name == 'constraint' else 1e-9)
    for key, (rows, _) in targets.items():
        assert counters[key] == len(rows)


def main():
    summary, initial = table('bridge'), table('bridge-constraints')
    layers, core = table('bridge-layer'), table('bridge-core')
    assert [r['eps'] for r in summary] == [.08, .04, .02, .01]
    assert len(layers) == 804 and len(core) == 1004
    controls = []
    for row, source in zip(summary, initial, strict=True):
        assert row['eps'] == source['eps'] and 0 < row['r0'] <= .002
        close(row['mass'], source['mass'], 0.)
        check_layer(row, [r for r in layers if r['eps'] == row['eps']])
        controls.append(check_core(row, [r for r in core if r['eps'] == row['eps']]))
    radius = summary[0]['r0']
    coarse = bridge.core(radius, 500)
    for key in ('turn', 'cutoff_time', 'null_distance', 'velocity', 'field', 'scale'):
        close(coarse[key], summary[0][key], 1e-9, 1e-8)
    print('Four collars and eight independent homogeneous evolutions agree.')
    runs, history, frames = table('collar'), table('collar-history'), table('collar-profile')
    ref = check_runs(runs, controls[0])
    check_traces(history, frames, ref)
    replay(radius, runs, history, frames)
    print('C++ replay: all runs, profiles and histories agree.')


if __name__ == '__main__':
    main()
