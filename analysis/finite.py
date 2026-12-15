"""One exact constraint cell, integrated in scaled variables. No spacetime grid."""
import csv
import json
import math
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
S, RHO = 1.44, .5
D = S - RHO**2
HEADER = ('branch,n,c,H2,Dplus0,Dminus0,mean_F,energy_cell_over_d,'
          'density_cell_max_sampled,dr_over_d,dA_over_d,dB_over_d,'
          'energy_leading,excursion_leading,log_tide_leading,log_tide_second').split(',')


def smooth(x):
    # Flat at both ends, evaluated by a stable logistic.
    z = np.clip(x, 1e-10, 1-1e-10)
    return np.exp(-np.logaddexp(0, 1/z-1/(1-z)))


def bump(y, x0, x1, w):
    return smooth((y-x0)/w)*smooth((x1-y)/w)


def complement(y, x0, x1, w):
    # 1 - a*b evaluated without subtracting a number close to one.
    s1, s2 = (y-x0)/w, (x1-y)/w
    return smooth(1-s1)+smooth(s1)*smooth(1-s2)


def mean(z):
    # Composite Simpson on the full RK half-grid.
    return float((z[0]+z[-1]+4*z[1::2].sum()+2*z[2:-1:2].sum())/(3*(len(z)-1)))


def profiles(steps):
    y = np.linspace(0, 1, 2*steps+1)
    h = bump(y, .5, .95, .075)
    u = bump(y, .30, .40, .03)
    v = bump(y, .10, .20, .03)
    g = bump(y, .26, .44, .04)-bump(y, .06, .24, .04)
    left = complement(y, .26, .44, .04)+bump(y, .06, .24, .04)
    right = complement(y, .06, .24, .04)+bump(y, .26, .44, .04)
    return g, left, right, h/mean(h), u*u/mean(u*u), v*v/mean(v*v)


def cell(n, c, profiles, traces=None):
    g, l0, j0, h, plus, minus = profiles
    steps = (len(h)-1)//2
    d, delta = n**-14, n**-6
    # Avoid subtracting (1-delta) from 1 for very large n.
    L, J = l0+delta*g, j0-delta*g
    base = n**-8 + (c*c/(2*n))*h*h
    k = delta/(2-delta)
    left, right = mean(base/L), mean(base/J)
    jm = np.column_stack((L, J, (1-delta)*g, base, plus, minus)).tolist()
    r0, q0 = math.sqrt(S), n**-3

    def rhs(i, z):
        # z = (T/d,(r-r0)/d,(A-q0)/d,(B-q0)/d, E/d, integral F dy)
        l, j, slope, floor, pos, neg = jm[i]
        r, A, B = r0+d*z[1], q0+d*z[2], q0+d*z[3]
        sigma = -n*d*z[0]
        core = .5*(1-A*B)
        x, y = core+n*r*A-left, core-n*r*B-right
        dp, dm = (x-k*y)/(1-k*k), (y-k*x)/(1-k*k)
        if min(dp, dm) <= 0:
            raise ValueError((n, c, dp, dm))
        f2 = floor + delta*(dp*pos+dm*neg)
        C = (core+.5*math.expm1(2*sigma))/r
        fac = math.exp(-sigma)/math.sqrt(l*j)
        density = 2*f2*(fac/r)**2
        return np.array((slope, .5*(l*A+j*B), n*l*A+j*C-f2/(r*l),
                         -n*j*B+l*C-f2/(r*j), f2*fac, math.sqrt(f2))), density, dp, dm

    samples = []
    z = np.zeros(6)
    _, peak, dp, dm = rhs(0, z)
    for i in range(0, 2*steps, 2):
        a, p0, *_ = rhs(i, z)
        if traces is not None and i % (2*steps//500) == 0:
            samples.append(round(float(p0), 9))
        b, p1, *_ = rhs(i+1, z+a/(2*steps))
        b2, p2, *_ = rhs(i+1, z+b/(2*steps))
        e, p3, *_ = rhs(i+2, z+b2/steps)
        peak = max(peak, p0, p1, p2, p3)
        z += (a+2*(b+b2)+e)/(6*steps)
    if traces is not None:
        samples.append(round(float(rhs(2*steps,z)[1]), 9))
        traces.append(samples)
    assert abs(z[0]) < 1e-13
    return [mean(h*h), dp, dm, z[5], z[4], peak, z[1], z[2], z[3]]


def series(steps=4000, traces=None):
    shapes = profiles(steps)
    if traces is not None:
        traces.append([round(float(x), 9) for x in shapes[0][::2*steps//500]])
    for branch in (0, 1):
        for power in range(2, 13):
            n = 2**power
            c = n**(-.25) if branch else .5
            row = cell(n, c, shapes, traces)
            yield [branch, n, c, *row, row[0]*c*c*D,
                   2*math.sqrt(2*S*n)*c*math.log(1/RHO), 2*D*n*n,
                   2*c*c*n*(S*math.log(S/RHO**2)-D)]


def render(rows, traces):
    vals = [[float(format(x, '.12g')) for x in [*row[:10], *row[12:]]] for row in rows]
    return 'window.finite60='+json.dumps([vals,traces], separators=(',', ':'))+';\n'


if __name__ == '__main__':
    traces = []
    rows = list(series(traces=traces))
    with (ROOT/'data/finite-cell.csv').open('w', newline='') as f:
        writer = csv.writer(f, lineterminator='\n')
        writer.writerow(HEADER)
        for row in rows:
            writer.writerow([format(v, '.16g') for v in row])
    (ROOT/'assets/finite-data.js').write_text(render(rows,traces), encoding='utf-8')
    print(len(rows), 'cells')
