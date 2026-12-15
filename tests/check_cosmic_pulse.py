"""Independent checks of the saved Lambda>0 short-pulse data.

Run python3 -B tests/check_cosmic_pulse.py with NumPy. No nonlinear evolution
is repeated. Gauss--Legendre primitives replace uniform panels and Fourier
expansions. Also compute the first correction at the double cancellation.
Grid differences are empirical diagnostics, not certified error bounds.
"""

import csv
from math import atanh, isclose, isfinite, log, pi, sqrt, tanh
from pathlib import Path

import numpy as np
from numpy.polynomial.legendre import leggauss, legvander

FILE = Path(__file__).resolve().parents[1] / 'data' / 'cosmic-pulse.csv'
R, H2, L = 6., 1/216, log(5/3)
PROFILES = ('symmetric', 'mass', 'dual')
EXPONENTS = (3, 4, 5, 6, 7, 8, 9, 10, 12, 14)


def gauss(n):
    """Weights and matrix integrating interpolation from 0 to each node."""
    x, weights = leggauss(n)
    s, weights = (x+1)/2, weights/2
    p = legvander(x, n)
    mat = (s[:, None] + (p[:, 2:] - p[:, :-2]) @ p[:, 1:-1].T/2)*weights
    assert np.max(abs(mat @ (s**4) - s**5/5)) < 2.e-14
    return s, weights, mat


def quadrature(name, n):
    s, weights, mat = gauss(n)
    if name == 'dual':
        q = np.exp(L/3)
        lengths = np.array([q, q+1, 1.])**(2/3)
        lengths /= sum(lengths)
        energies = [1/3]*3
    else:
        a = .5 if name == 'symmetric' else .8553600918389743
        lengths, energies = [.5, .5], [a, 1-a]
    g = np.sin(pi*s)**6
    gp = 6*pi*np.sin(pi*s)**5*np.cos(pi*s)
    D = weights @ gp**2
    assert abs(D-189*pi*pi/256) < 2.e-13
    nodes, wt, f, fp = [], [], [], []
    start = 0.
    prim = np.zeros((len(lengths)*n,)*2)
    for j, (width, energy) in enumerate(zip(lengths, energies)):
        a = (-1)**j*sqrt(R*L*energy*width/D)
        nodes.extend(start+width*s)
        wt.extend(width*weights)
        f.extend(a*g)
        fp.extend(a*gp/width)
        i = j*n
        prim[i:i+n, :i] = wt[:i]
        prim[i:i+n, i:i+n] = width*mat
        start += width
    return tuple(map(np.array, (nodes, wt, f, fp)))+(prim,)


def end_mass(data, w, beta):
    """Initial constraint evaluated independently for each tabulated beta."""
    t, wt, f, fp, prim = data
    r = R-w*(1-t)
    q = w*f/(2*r)
    src = beta**2*((fp-q)**2+q**2)
    # Integrating factor from t up to the last slice.
    decay = np.exp((prim-wt) @ (src/r))
    return .5*(wt @ (decay*src*(1-H2*r*r)))


def limits(name, n):
    data = quadrature(name, n)
    t, wt, f, fp, prim = data
    I = prim @ fp**2/R
    assert abs(wt @ fp**2/R - L) < 2e-14
    d = 1-H2*R**2
    kappa = np.exp(I)/(2*d)
    mu = .5*R*d*(1-np.exp(-I))
    Cm, Ck = wt @ (mu*kappa*f), wt @ (kappa*f)
    B = (wt-prim) @ (kappa*(mu-1)*f)
    layer = (d-2/R)/(2*R**6)*(wt @ B**2)
    assert layer > 0

    # Coefficients of Y/w^(3/2) and psi/sqrt(w) at fixed r in [3,6].
    s, weights, matrix = gauss(n)
    r = (3+3*s)[None, :]
    grav = 1-H2*r**2
    F = grav - 2/r
    Y = 2*(Cm/r**3-H2*Ck)
    W = -Cm*(1/r**2-1/R**2)+2*H2*Ck*(R-r)
    phi3 = -Cm/36 + Ck/108
    if name == 'dual':
        assert abs(Cm)+abs(Ck) < 1.e-14
        # Differentiate the constraint on Sigma in w at fixed t. beta(0)=1,
        # with beta'(0) chosen to make the terminal mass derivative vanish.
        E = np.exp(I)
        fs = d-2*mu/R
        c = (mu/R**2-H2*R)*(t-1)
        base = E*(c*fp**2-fs*f*fp/(2*R))
        gain = E*fs*fp**2
        gamma = -(wt @ base)/(wt @ gain)
        m1s = (prim @ (base+gamma*gain))/E
        k1s = -2*kappa*(c-m1s/R)/fs

        # For each time node integrate leading Y in r, m_r and (log kappa)_r.
        cm = (prim @ (kappa*mu*f))[:, None]
        ck = (prim @ (kappa*f))[:, None]
        mu, kap, f = (a[:, None] for a in (mu, kappa, f))
        y0 = 2*(cm/r**3-H2*ck)
        w1 = gamma*f-cm*(1/r**2-1/R**2)+2*H2*ck*(R-r)
        m1 = m1s[:, None]-f**2/4*(1/r-1/R-mu*(1/r**2-1/R**2)-H2*(R-r))
        k1 = k1s[:, None]-kap*f**2/4*(1/r**2-1/R**2)
        speed = kap*(grav-2*mu/r)
        slope = 2*kap*(mu/r**2-H2*r)
        slope1 = 2*(k1*(mu/r**2-H2*r)+kap*m1/r**2)

        # In areal coordinates (Y/w^1.5)_t=lambda_r*(psi/sqrt(w))/r
        # - w*(lambda Y/w^1.5)_r. The leading Y vanishes at t=1, so
        # the O(w) displacement of A does not affect the next primitive.
        Y = wt @ ((slope1*f+slope*w1)/r-slope*y0+6*speed*cm/r**4)
        at_A = -(wt @ B)/R**3
        W = at_A-3*(weights-matrix) @ Y
        phi3 = (at_A-3*(weights @ Y))/3
    core = .75*(weights @ (F*(Y-W/r)**2).ravel())
    assert core > 0 and phi3 > 0
    # First two orders of F at u=3 using the de Sitter tortoise coordinate.
    H = sqrt(H2)
    rho = tanh((atanh(H*R)-atanh(H*3))/2)/H
    lapse = 1-H2*rho**2
    r1 = -lapse/(2*d)+wt @ (kappa*(lapse-2*mu.ravel()/rho))
    fstar = lapse-2/rho
    fstar1 = 2*(1/rho**2-H2*rho)*r1
    return data, np.array([Cm, Ck, layer, core, phi3, fstar, fstar1])


def check(name, rows):
    assert [row['k'] for row in rows] == list(EXPONENTS)
    data, values = limits(name, 64)
    _, check_values = limits(name, 48)
    assert np.allclose(values, check_values, atol=5e-15, rtol=2.e-10)
    cm, ck, layer, core, phi3, f0, f1 = values
    if name == 'mass':
        assert abs(cm) < 1e-14 and ck > .02
    elif name == 'symmetric':
        assert cm < -.025 and ck < -.01
    dual = name == 'dual'
    powers = {'dm': 4 if dual else 3, 'dm_layer': 4, 'dm_core': 5 if dual else 3,
              'maxphi': 2.5 if dual else 1.5}
    for row in rows:
        assert all(map(isfinite, row.values()))
        w = row['w']
        assert w == 2**(-row['k']) and abs(1-row['beta']) < .015*w
        assert abs(end_mass(data, w, row['beta'])-1) < 3.e-11
        assert abs(row['Cm']-cm) < 1.e-14 and abs(row['Ck']-ck) < 1.e-14
        assert -.272 < row['Fstar'] < -.2196
        assert abs(row['Fstar']-f0-w*f1) < w*w
        assert isclose(row['dm_layer']+row['dm_core'], row['dm'], rel_tol=2e-14)
        assert abs(row['m3']-(1-row['dm'])) < 3e-16
        assert abs(row['mA']-(1-row['dm_layer'])) < 3e-16
        assert row['rmax'] == 3. and row['phi3'] == row['maxphi'] > 0
        assert row['dm_core'] > 0 and row['dm_layer'] > 0
        assert 0 <= row['residual'] < 2.5e-13
        # The CSV stores absolute differences, not the sign of each change.
        # Both possible values of the coarser grid are covered below.
        for key, bound in (('dm_core', 3.8e-5), ('dm_layer', 1.1e-10),
                           ('maxphi', 2.1e-5)):
            gap = row['d_'+key]
            assert 0 <= gap < bound*row[key]
        for key, column in (('dm', 'dm_scaled'), ('dm_core', 'core_scaled'),
                            ('maxphi', 'maxphi_scaled')):
            assert isclose(row[key]/w**powers[key], row[column], rel_tol=2e-14)
        for key, value in (('dm_layer', layer), ('dm_core', core), ('maxphi', phi3)):
            expected = value*w**powers[key]
            assert (abs(row[key]-expected)+row['d_'+key])/expected < 1.3*w

    # Empirical exponents from the two narrowest pulses. Test both grids.
    def gap(row, key):
        if key == 'dm':
            return row['d_dm_core']+row['d_dm_layer']
        return row['d_'+key]
    a, b = rows[-2:]
    slopes = []
    for key, exponent in powers.items():
        for sign in (-1, 1):
            slope = log((a[key]+sign*gap(a, key))/(b[key]-sign*gap(b, key)))/log(4)
            assert abs(slope-exponent) < .001
        slopes.append(log(a[key]/b[key])/log(4))
    print(f"{name}: Cm={cm:.10g}, Ck={ck:.10g}, layer={layer:.10g}, "
          f"core={core:.10g}, phi3={phi3:.10g}, slopes={np.array(slopes)}")


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("Run without -O")
    groups = {key: [] for key in PROFILES}
    with FILE.open(encoding='ascii', newline='') as stream:
        for line in csv.DictReader(stream):
            group = groups[line.pop('profile')]
            group.append({key: float(val) for key, val in line.items()})
    for profile in PROFILES:
        check(profile, groups[profile])
    print("OK: 30 rows, initial constraints, moments, leading powers and grid differences")
