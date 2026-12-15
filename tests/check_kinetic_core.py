"""Independent integration and rational bounds for kinetic-core.md."""
import csv
from fractions import Fraction as F
from math import exp, fsum, isfinite, log
from pathlib import Path

DATA = Path(__file__).resolve().parents[1]/'data'
BETA = .65**1.5
N = 16384


def bump(u):
    return exp(1-1/(1-u*u)) if abs(u) < 1 else 0.


# Composite trapezoids for the normalization, Simpson panels for the CDF.
density = [bump(j/N-1) for j in range(2*N+1)]
I = fsum(density)/(2*N)
cdf = [0.]
for j in range(0, 2*N, 2):
    cdf.append(cdf[-1]+(density[j]+4*density[j+1]+density[j+2])/(6*N*I))
assert abs(cdf[-1]-1) < 1e-12


def transition(t):
    j = min(N-1, max(0, int(N*t)))
    z = t*N-j
    s = cdf[j]+z*z*(3-2*z)*(cdf[j+1]-cdf[j])
    s += z*(1-z)*((1-z)*density[2*j]-z*density[2*j+2])/(I*N)
    return s, bump(2*t-1)/I


def rate(t):
    if t < .02:
        s, ds = transition(50*max(0., t))
        h = -1/(BETA-1.5*t)
        return h-(1+h)*s, -1.5*h*h*(1-s)-50*ds*(1+h)
    if t < 1.2:
        return -1., 0.
    s, ds = transition(min(1., 50*(t-1.2)))
    u, du = transition(min(1., max(0., 50*(t-1.22))))
    return (s-1)+40*u, 50*ds+2000*du


def solve(rows, step):
    # RK4 for log(a), log(Theta), conformal time and integral Hdot/a.
    # The last two integrals start at T, where the incoming ray is homogeneous.
    def rhs(t, v):
        H, Hd = rate(t)
        inv = exp(-v[0])
        return H, H-2*exp(v[1]), inv, Hd*inv

    def add(v, factor, d):
        return tuple(x+factor*y for x, y in zip(v, d))

    state = (0., 0., 0., 0.)
    result = [state]
    for left, right in zip(rows, rows[1:]):
        start, end = left['t'], right['t']
        n = round((end-start)/step)
        assert n > 0
        h = (end-start)/n
        if start == 1.2:
            state = state[:2]+(0., 0.)
        for j in range(n):
            t = start+j*h
            k1 = rhs(t, state)
            k2 = rhs(t+h/2, add(state, h/2, k1))
            k3 = rhs(t+h/2, add(state, h/2, k2))
            k4 = rhs(t+h, add(state, h, k3))
            state = tuple(x+h*(p+2*q+2*r+s)/6
                          for x, p, q, r, s in zip(state, k1, k2, k3, k4))
        result.append(state)
    scale = exp(result[next(i for i, r in enumerate(rows) if r['t'] == 1.22)][0])
    return [(exp(a)/scale, exp(b), tau*scale, ene*scale) for a, b, tau, ene in result]


def residual(x, y, tol=3e-9):
    err = abs(x-y)/max(1, abs(y))
    assert err < tol, (x, y, err)
    return err


def reference(rows):
    assert len(rows) == 802 and rows[0]['t'] == -4.06 and rows[-1]['t'] == 1.6
    assert all(isfinite(v) for row in rows for v in row.values())
    hi = solve(rows, .0001)
    lo = solve(rows, .0002)
    err = mesh = 0.
    for row, fine, coarse in zip(rows, hi, lo):
        t, a, th = row['t'], row['a'], row['Theta']
        H, Hd = rate(t)
        err = max(err, residual(a, fine[0]), residual(th, fine[1]),
                  residual(row['H'], H), residual(row['Hdot'], Hd))
        mesh = max(mesh, residual(fine[0], coarse[0], 5e-8),
                   residual(fine[1], coarse[1], 5e-8))
        H, Hd = row['H'], row['Hdot']
        k0, k1, k2, g, dg = (row[k] for k in ('k0', 'k1', 'k2', 'g', 'gdot'))
        # Recompute the Einstein equations and both principal coefficients.
        rho, pr = k1-k0+3*H*g, k0
        d = k1+k2-dg+6*H*g+1.5*g*g
        n = k1+dg+4*H*g-.5*g*g
        assert d > n > 0 and a >= 1 and th > 0
        residual(H-g/2, th)
        residual(rho, 3*H*H)
        residual(rho+pr, -2*Hd)
        residual(d, row['D'])
        residual(n, row['N'])
        residual(n/(2*th*th), row['F_S'], 1e-7)
        residual(d/(2*th*th), row['G_S'], 1e-7)
        residual(n/d, row['c2'], 1e-7)
        assert (row['F_S'], row['G_S'], row['c2']) == (1., 4., .25)
    i = next(j for j, p in enumerate(rows) if p['t'] == 1.25)
    a, th, distance, integral = hi[i]
    xT = exp(.01)*(.02+distance)
    K = exp(.01)/(1+xT)
    final = K*(.8-1/a)
    unweighted, weighted = -2*K*integral, -2*(1+final)
    assert final > .33 and unweighted < -70 and weighted < -2.66
    residual(xT, .064047014554209)
    residual(unweighted, -71.42997445)
    assert 50 < 1/th < 110
    print(f'FLRW rows={len(rows)}, scaled residual={err:.3g}, mesh={mesh:.3g}')
    print(f'xT={xT:.10f}, Rprime={final:.10f}, weighted={weighted:.9f}, '
          f'unweighted={unweighted:.9f}')
    return 1/th


def bounds(u):
    # Truncation through degree n is a lower bound for exp(x) when x>0
    # or when n is odd, by the sign of the Lagrange remainder.
    def lower(x, n=32):
        value = F(1)
        for j in range(n, 0, -1):
            value = 1+x*value/j
        return value
    assert F(524, 1000)**2 < F(65, 100)**3 < F(525, 1000)**2
    assert lower(F(119, 100)) > F(328, 100)
    assert lower(F(4, 5)) > F(22, 10)
    assert 1/lower(F(-4, 5), 31) < F(223, 100)
    assert 1/lower(F(-119, 100), 31) < F(33, 10)
    assert 1/lower(F(-1, 100), 31) < F(1011, 1000)
    d_lo, d_hi = F(6614, 1000), F(6615, 1000)
    # a(0)>3.28. Bound powers in the dust integral by cubing.
    assert F(3523, 1000)**3 < d_lo**2
    assert F(651, 1000)**3 > F(525, 1000)**2
    dust = 2*(d_lo*F(3523, 1000)-F(525, 1000)*F(651, 1000))/(5*F(65, 100))
    assert dust > F(141, 10)
    area = F(328, 100)*dust+F(6, 5)
    assert area > 21*F(223, 100) and area > 46*F(1011, 1000)
    assert (d_lo/F(525, 1000))**2 > F(54, 10)**3
    assert (d_hi/F(524, 1000))**2 < F(55, 10)**3
    assert F(328, 100)*F(54, 10)+2*area > 50*F(223, 100)
    assert F(33, 10)*F(55, 10)/lower(F(-42, 1000), 31) < 20
    assert 20*(1+2*F(531, 100)) < 110*F(22, 10)
    # Canonical completion for every overshoot 0 < eps <= 1.
    assert F(111, 400000) < 1/(2*41*F(81, 2))
    assert 40*lower(F(4)) > F(81, 2)
    for eps in (1., .1, .01):
        k = 40+eps
        plateau = log(400000/eps)/k
        minimum = log(40*(k*u-1)/eps)/k
        assert 0 < minimum < plateau+.04
        at_drop = 1/k+111*exp(-k*plateau)
        at_end = 1/40+(at_drop-1/40)*exp(-.8)
        excess = eps/2*exp(-4.8)
        assert at_end < 1/(40+excess)
        print(f'eps={eps:g}, estimated lower bound {minimum:.6f}, construction time {plateau+.04:.6f}')


if __name__ == '__main__':
    with (DATA/'kinetic-core.csv').open() as stream:
        records = [{k: float(v) for k, v in row.items()} for row in csv.DictReader(stream)]
    bounds(reference(records))
