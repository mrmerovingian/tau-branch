"""Independent mass integration, optical checks and late-time energy algebra."""
import csv
from fractions import Fraction as F
from itertools import product
from math import exp, fsum, isclose, isfinite, log1p, pi, sqrt
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/'analysis'))
import loaded

ETA = 1/4096
AMPLITUDES = (0., 1e-8, 3e-8, 1e-7, 3e-7, 1e-6, 3e-6, 1e-5, 3e-5, 1e-4)
TRACKS = (18, 24, 32, 40)


def table(name):
    with (ROOT/'data'/(name+'.csv')).open() as stream:
        rows = [{k: float(x) for k, x in r.items()} for r in csv.DictReader(stream)]
    assert all(isfinite(v) for row in rows for v in row.values())
    return rows


def close(x, y, *, rel=3e-12, abs_tol=0.):
    assert isclose(x, y, rel_tol=rel, abs_tol=abs_tol), (x, y, x-y)


def shape(z):
    u = 2*z-1
    if abs(u) >= 1:
        return 0., 0.
    v = 1/(1-u*u)
    f = exp(-u*u*v)
    return f, -4*u*v*v*f


def check_ramp():
    assert ETA == loaded.ETA
    # Lower Darboux sum using exp(-u) >= max(0,1-u/32)^32.
    lower = sum(max(0, 1-F((128-2*j)**2, 128*j*(128-j)))**32
                for j in range(1, 64))/64
    assert lower > F(59, 100)
    assert 1/lower < F(17, 10)
    assert 20/lower < 34 < 48
    n = 8192
    # Composite trapezoids. The endpoint jets vanish to every order.
    I = fsum(shape(j/n)[0] for j in range(n))/n
    C = 4*pi/ETA * fsum(shape(j/n)[1]**2 for j in range(n))/n
    close(I, loaded.I)
    close(C, loaded.C)
    assert C*max(AMPLITUDES)**2 < .01
    close(loaded.moments(.5)[0], .5)
    close(loaded.moments(1)[1], .5)
    print(f'Darboux bound={float(lower):.10f}, trapezoid I={I:.12f}, C_f={C:.9f}')
    return C


def radius(z):
    # Invert P(r)-P(4)=eta*z directly, using u=sqrt(r)-2 to avoid cancellation.
    u = 3*ETA*z/8
    for _ in range(4):
        u -= (2*u+u*u+2*log1p(u/3)-ETA*z)/(2+2*u+2/(3+u))
    close(2*u+u*u+2*log1p(u/3), ETA*z, rel=1e-14)
    return (2+u)**2


def node(z):
    r = radius(z)
    f, df = shape(z)
    dr = ETA*(1+1/sqrt(r))
    return r, f, df/dr, dr


# Sixth order implicit three-stage Gauss method (not the RK4 in loaded.py).
g = sqrt(15)
NODES = (.5-g/10, .5, .5+g/10)
WEIGHTS = (5/18, 4/9, 5/18)
STAGES = ((5/36, 2/9-g/15, 5/36-g/30),
          (5/36+g/24, 2/9, 5/36-g/24),
          (5/36+g/30, 2/9+g/15, 5/36))


def shell(A, sign, grid):
    """Solve dm/dr=4πr²(e-Uj) outside the dust, retaining the A=0 limit."""
    def rate(mu, data):
        r, f, fp, dr = data
        U = -sqrt((1+2*A*A*mu)/r)
        # P and Q are divided by |A|. Form the stress from its two components.
        P = sign*(fp-U*f/r)/r
        Q = sign*(fp-f/r)/r
        rho, j = (P*P+Q*Q)/2, P*Q
        assert abs(U) < 1 and rho >= abs(j)-1e-12*max(1., rho)
        return 4*pi*r*r*(rho-U*j)*dr

    n = len(grid)
    assert n % 128 == 0
    mu = 0.
    results = [mu]
    for index, samples in enumerate(grid, 1):
        slopes = tuple(rate(mu, p) for p in samples)
        for _ in range(8):
            a, b, c = slopes
            new = tuple(rate(mu+(a*u+b*v+c*w)/n, p)
                        for (u, v, w), p in zip(STAGES, samples))
            error = max(abs(x-y) for x, y in zip(slopes, new))
            slopes = new
            if error <= 1e-14*max(1., *new):
                break
        else:
            raise AssertionError(('Gauss stages did not converge', index, A))
        mu += sum(w*p for w, p in zip(WEIGHTS, slopes))/n
        if index % (n//128) == 0:
            results.append(mu)
    return results


def grid(n):
    return [tuple(node((j+c)/n) for c in NODES) for j in range(n)]


def check_mass(C):
    summary = table('loaded')
    traces = table('loaded-shell')
    assert tuple(r['A'] for r in summary) == AMPLITUDES
    assert len(traces) == 129*len(summary)
    fine, coarse = grid(1024), grid(512)
    largest = endpoint = mesh_diff = 0.
    for i, row in enumerate(summary):
        A = row['A']
        pos = shell(A, 1, fine)
        neg = shell(A, -1, fine)
        assert pos == neg
        low_res = shell(A, 1, coarse)
        mesh_diff = max(mesh_diff, abs(pos[-1]-low_res[-1]))
        low = C/(1+pi*A*A/4)
        high = (C+3*pi*ETA/32)/(1-C*A*A/3)
        close(row['lower'], low)
        close(row['upper'], high)
        assert low <= row['mu'] <= high and low <= pos[-1] <= high
        assert 0 <= row['added'] <= .01
        close(row['added'], A*A*pos[-1])
        close(row['fraction'], 2*row['added'])
        close(row['r_end'], radius(1.))
        endpoint = max(endpoint, abs(row['mu']-pos[-1]))
        close(row['mu'], pos[-1])
        chunk = traces[129*i:129*(i+1)]
        assert chunk[0]['mu'] == chunk[0]['mass_added'] == 0
        assert all(a['mu'] <= b['mu'] for a, b in zip(chunk, chunk[1:]))
        for j, r in enumerate(chunk):
            z = j/128
            assert (r['A'], r['z']) == (A, z)
            close(r['r'], radius(z), abs_tol=1e-12)
            close(r['F'], shape(z)[0])
            close(r['mass_added'], A*A*r['mu'])
            close(r['inward_velocity'], -sqrt((1+2*r['mass_added'])/r['r']))
            close(r['inward_velocity'], -sqrt((1+2*A*A*pos[j])/radius(z)), rel=1e-10)
            # Absolute error scaled by C_f, including the flat leading edge.
            largest = max(largest, abs(r['mu']-pos[j])/C)
        close(chunk[-1]['mu'], row['mu'])
        close(chunk[-1]['r'], row['r_end'])
        close(loaded.constraint(A)['mu'], row['mu'])
    print(f'Mass: max |Δμ| endpoint={endpoint:.3g}, 512→1024={mesh_diff:.3g}, '
          f'max |Δμ|/C_f in profiles={largest:.3g}')
    assert largest < 5e-9 and mesh_diff < 1e-7


def check_rays():
    records = table('loaded-rays')
    assert [(p['H'], p['t_r']) for p in records] == list(product(TRACKS, (.04, .05, .06)))
    red = sqrt(.75)
    worst_time = worst_ratio = worst_diff = 0.
    for row in records:
        H, t = row['H'], row['t_r']
        ref = loaded.smooth_ray(H, t, n=512)
        coarse = loaded.smooth_ray(H, t, n=256)
        assert row.keys() == ref.keys()
        for key in ref:
            close(row[key], ref[key])
            close(ref[key], coarse[key], rel=1e-9)
        worst_time = max(worst_time, abs(ref['v']-coarse['v']))
        worst_ratio = max(worst_ratio, abs(ref['ratio']-coarse['ratio']))
        close(row['v']-row['t_i'], ETA/2)
        assert .026 < row['x_0'] < .097 and 1 < row['x_surface'] < 4
        assert -4 < row['t_i'] < -.5 and row['ratio'] > red*exp(-1.2)/4
        assert (.8**1.5-1.5*row['t_i'])**(2/3) < 4  # initial shell outside dust
        # Independent dτ_em/dt_r from v rather than the Jacobi equation.
        step = -3e-5 if t > .05 else 3e-5
        vals = [coarse['v']] + [loaded.smooth_ray(H, t+j*step, n=256)['v']
                                 for j in range(1, 5)]
        deriv = fsum(c*v for c, v in zip((-25, 48, -36, 16, -3), vals))/(12*step)
        worst_diff = max(worst_diff, abs(red*deriv-row['ratio']))
        close(red*deriv, row['ratio'], rel=1e-8)
    for i in range(0, len(records), 3):
        start, center, end = (r['v'] for r in records[i:i+3])
        assert start < center-ETA/2 < center+ETA/2 < end
    print(f'Rays: 256→512 max |Δv|={worst_time:.3g}, |Δratio|={worst_ratio:.3g}, '
          f'finite-difference error={worst_diff:.3g}')


def matrix(entry):
    return tuple(tuple(entry(i, j) for j in range(4)) for i in range(4))


def mm(a, b):
    return matrix(lambda i, j: sum(a[i][k]*b[k][j] for k in range(4)))


def boost(i):
    return matrix(lambda a, b: int((a, b) in ((0, i), (i, 0))))


def action(b, h):
    bh, hb = mm(b, h), mm(h, b)
    return matrix(lambda i, j: bh[i][j]+hb[i][j])


def check_operator():
    # Integer arithmetic throughout. 8I-M-2vI = sum A_i² + 2η tr_η.
    axes = range(1, 4)
    B = [boost(i) for i in axes]
    eta = (-1, 1, 1, 1)
    basis = [(8, matrix(lambda i, j: int(i == j == 0))),
             (8, matrix(lambda i, j: int(i == j != 0)))]
    basis.extend((6, b) for b in B)
    basis.extend((2, matrix(lambda i, j: int(i == j == a)-int(i == j == a+1)))
                 for a in (1, 2))
    basis.extend((2, matrix(lambda i, j: int((i, j) in ((a, b), (b, a)))))
                 for a in axes for b in axes if a < b)
    assert len(basis) == 10
    for eigenvalue, h in basis:
        trace = sum(eta[i]*h[i][i] for i in range(4))
        terms = [action(b, action(b, h)) for b in B]
        operator = matrix(lambda i, j: sum(t[i][j] for t in terms)
                          +2*eta[i]*trace*(i == j))
        assert operator == matrix(lambda i, j: eigenvalue*h[i][j])
        # -2v >= 12. These are lower bounds on the M and L eigenvalues.
        m_min = 8+12-eigenvalue
        assert m_min-2 >= 10 and 9-4*m_min < 0
    # B(ξ)^3=|ξ|²B(ξ) exactly. Each entry has degree ≤3 in each variable,
    # so a 4³ tensor grid proves the identity by interpolation. Symmetry then
    # gives ||B(ξ)|| ≤ |ξ| and ||B(ξ)h+hB(ξ)|| ≤ 2|ξ| ||h||.
    for xi in product(range(4), repeat=3):
        b = matrix(lambda i, j: sum(x*c[i][j] for x, c in zip(xi, B)))
        norm2 = sum(x*x for x in xi)
        assert mm(mm(b, b), b) == matrix(lambda i, j: norm2*b[i][j])
    print('Late core: 10 exact eigenvectors (2+3+5), L ≥ 10I, Fourier bound verified')


if __name__ == '__main__':
    check_operator()
    check_mass(check_ramp())
    check_rays()
