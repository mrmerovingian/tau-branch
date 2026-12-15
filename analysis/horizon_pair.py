"""Finite radial strip for two characteristic Einstein–scalar data sets.

Run python3 -B analysis/horizon_pair.py with NumPy. Units 8 pi G = 1,
zero charge, b_H=1, h(infinity)=1. The calculation stops at finite x=r-h;
no extension to spatial infinity and no horizon-identification test.
"""
import csv
from math import sqrt
from pathlib import Path

import numpy as np

DATA = Path(__file__).resolve().parents[1] / "data"
EPS = 0.02
WIDTH = 1/8
DURATION = 32
RATE = 64
STAR = 1.5
XMAX = 5/8
FIELDS = "v h a_coh a_alt phi_coh phi_alt tau_coh tau_alt m_coh m_alt".split()
GRID_FIELDS = "steps nx tail dh da dphi dtau dm radial_error".split()


def bump(t):
    t = np.asarray(t)
    ans = np.zeros_like(t)
    m = abs(t) < 1
    ans[m] = np.exp(-t[m]**2/(1-t[m]**2))
    return ans


def pulse(steps):
    # Two identical translates, half a unit apart, of one bump with unit area.
    # Quarter time steps supply the midpoint of each half step in h, P.
    z, w = np.polynomial.legendre.leggauss(192)
    area = WIDTH*(w @ bump(z))
    t = np.arange(2*steps)/(4*steps)
    rates = (EPS/area*bump((t-.25)/WIDTH))**2
    # Independent Gauss integration on each half-step gives the scalar value,
    # so differencing two almost cancelling pulses is unnecessary.
    z, w = np.polynomial.legendre.leggauss(12)
    t = (np.arange(steps)[:, None]+(z+1)/2)/(2*steps)
    primitive = np.r_[0, np.cumsum(bump((t-.25)/WIDTH) @ w)/(4*steps*area)]
    assert abs(primitive[-1]-1) < 2e-12
    first = np.r_[primitive[:-1], np.ones(steps)]
    second = np.r_[np.zeros(steps), primitive[:-1]]
    shapes = np.stack((first+second, first-second), axis=1)
    fields = np.empty((2*steps*DURATION+1, 2))
    for n in range(DURATION):
        start = (-2/sqrt(n), 0) if n else (0, 0)
        fields[n*2*steps:(n+1)*2*steps] = EPS*(np.array(start)+weight(n)*shapes)
    fields[-1] = (-2*EPS/sqrt(DURATION), 0)
    return rates.tolist()*2+[0.], fields


def weight(n):
    return 1/sqrt(n)-1/sqrt(n+1) if n else -1.


def horizon(steps, tail, rates):
    # Backward RK4, h'=P/h and P'=P/(2h)-h^2 (a')^2/2.
    # Both profiles have the same (a')^2. The terminal condition drops
    # pulses starting at tail, whose effect is checked by doubling tail.
    assert tail >= DURATION
    dt = -.5/steps
    h, p = 1., 0.
    hp = np.empty((DURATION*2*steps+1, 2))
    for n in range(tail-1, -1, -1):
        d2 = weight(n)**2
        for j in range(4*steps, 0, -2):
            if n < DURATION:
                hp[2*steps*n+j//2] = h, p
            a = p/h
            b = .5*(a-h*h*d2*rates[j])
            x, y = h+.5*dt*a, p+.5*dt*b
            c = y/x
            d = .5*(c-x*x*d2*rates[j-1])
            x, y = h+.5*dt*c, p+.5*dt*d
            e = y/x
            f = .5*(e-x*x*d2*rates[j-1])
            x, y = h+dt*e, p+dt*f
            g = y/x
            k = .5*(g-x*x*d2*rates[j-2])
            h += dt/6*(a+2*c+2*e+g)
            p += dt/6*(b+2*d+2*f+k)
    hp[0] = h, p
    assert .9 < h < 1 and (hp[:, 1] > 0).all() and (hp[:, 1] < .1).all()
    return hp


def primitive(f, dx):
    # Fourth-order integral of the cubic through each adjacent stencil.
    out = np.empty_like(f)
    out[:, 0] = 0
    out[:, 1] = 9*f[:, 0]+19*f[:, 1]-5*f[:, 2]+f[:, 3]
    out[:, 2:-1] = 13*(f[:, 1:-2]+f[:, 2:-1])-f[:, :-3]-f[:, 3:]
    out[:, -1] = 9*f[:, -1]+19*f[:, -2]-5*f[:, -3]+f[:, -4]
    return np.cumsum(out, axis=1)*(dx/24)


def right_derivative(f, dx):
    # Third-order upwind-biased differencing for positive transport speed.
    # Speed vanishes at x=0; at the right edge use a backward derivative.
    out = np.empty_like(f)
    out[:, 0] = 0
    out[:, 1] = -2*f[:, 0]-3*f[:, 1]+6*f[:, 2]-f[:, 3]
    out[:, 2:-1] = 2*f[:, 3:]+3*f[:, 2:-1]-6*f[:, 1:-2]+f[:, :-3]
    out[:, -1] = 11*f[:, -1]-18*f[:, -2]+9*f[:, -3]-2*f[:, -4]
    return out/(6*dx)


def solve(steps, nx, tail):
    assert steps % RATE == 0
    rates, av = pulse(steps)
    hp = horizon(steps, tail, rates)
    x = np.linspace(0., XMAX, nx+1)
    dx, dt = XMAX/nx, 1/steps
    # Evolve Y=Z+a to remove the explicit derivative of the pulse.
    # The first and second rows are the coherent and alternating profiles.
    Y = np.zeros((2, nx+1))
    tau = np.zeros(2)
    rows = []
    discrepancy = 0.

    def rhs(j, y, output=False):
        nonlocal discrepancy
        h, p = hp[j]
        r = x+h
        psi = h*av[j, :, None]+primitive(y, dx)
        radial = y-psi/r   # r*phi_r
        b = np.exp(primitive(radial**2/(2*r), dx))
        twice = 2*p+primitive(b, dx)
        lam = twice/(2*r)
        speed = lam-p/h
        dy = -speed*right_derivative(y, dx) - (.5*b-lam)*radial/r

        # Four-point interpolation at fixed areal radius, not fixed x.
        pos = (STAR-h)/dx
        i = int(pos)
        z = pos-i
        coeff = np.array([-z*(z-1)*(z-2)/6, (z+1)*(z-1)*(z-2)/2,
                          -(z+1)*z*(z-2)/2, (z+1)*z*(z-1)/6])

        def at(f):
            return f[:, i-1:i+3] @ coeff

        bs, twice_s = at(b), at(twice)
        if output:
            assert np.all(speed[:, 1:] > 0) and np.all(speed*dt < .65*dx)
            mass = (STAR-twice_s/bs)/2
            # Independent radial integration of m_r=2 lambda (r phi_r)^2/(4b).
            check = h/2-p + at(primitive(.5*lam*radial**2/b, dx))
            discrepancy = max(discrepancy, float(np.max(abs(check-mass))))
            rows.append((j/(2*steps), h, *av[j], *(at(psi)/STAR), *tau, *mass))
        return dy, np.sqrt(bs*twice_s/STAR)

    for i in range(steps*DURATION):
        j = 2*i
        k1, l1 = rhs(j, Y, i % (steps//RATE) == 0)
        k2, l2 = rhs(j+1, Y+dt/2*k1)
        k3, l3 = rhs(j+1, Y+dt/2*k2)
        k4, l4 = rhs(j+2, Y+dt*k3)
        Y += dt/6*(k1+2*k2+2*k3+k4)
        tau += dt/6*(l1+2*l2+2*l3+l4)
    rhs(2*steps*DURATION, Y, True)
    table = np.asarray(rows)
    assert np.isfinite(table).all() and table.shape == (DURATION*RATE+1, len(FIELDS))
    assert (np.diff(table[:, [0, 1, 6, 7]], axis=0) > 0).all()
    return table, discrepancy


def save(filename, names, entries):
    with (DATA/filename).open("w", newline="") as out:
        writer = csv.writer(out, lineterminator="\n")
        writer.writerow(names)
        writer.writerows([format(float(x), ".16g") for x in row] for row in entries)


def main():
    grids = [(128, 128, 512), (256, 256, 512), (512, 512, 256), (512, 512, 512)]
    runs = []
    for grid in grids:
        table, discrepancy = solve(*grid)
        runs.append((grid, table, discrepancy))
        print(grid, 'final:', table[-1], 'mass residual:', discrepancy, flush=True)
    ref = runs[-1][1]
    errors = []
    for grid, table, discrepancy in runs:
        err = abs(table-ref)
        maxima = [err[:, i:j].max() for i, j in [(1, 2), (2, 4), (4, 6), (6, 8), (8, 10)]]
        errors.append((*grid, *maxima, discrepancy))
        print(*grid, 'errors vs finest', *maxima)
    save('horizon-pair.csv', FIELDS, ref)
    save('horizon-grids.csv', GRID_FIELDS, errors)


if __name__ == '__main__':
    main()
