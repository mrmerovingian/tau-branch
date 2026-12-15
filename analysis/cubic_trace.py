"""Trace obstruction on the closed FLRW part of the paired-readout geometry.

The small point sets give exact minimax residuals on those sets only. See
tests/check_cubic_trace.py for a rational enclosure independent of these floats.
"""
import csv
from math import exp, fsum
from pathlib import Path

if __package__:
    from . import parent
else:
    import parent


ROOT = Path(__file__).resolve().parents[1]
COLS = 'eta r H C R E4 boxR r6 TK'.split()
DUAL = 'mode eta R E4 boxR r6 TK weight residual floor constant euler box extra'.split()
POINTS = {
    'conformal': (-130, -43, 245, 258),
    'kinetic': (-130, -123, 245, 258, 465),
    'K': (-135, -45, -44, 246, 266),
}


def jet(j):
    """C and its first three conformal-time derivatives at eta=j/1000."""
    for a,b,start,stop in ((-140,-120,0,1.1), (-60,-40,1.1,0),
                           (230,270,0,-3.5), (520,560,-3.5,0)):
        if a < j < b:
            s = (j-a)/(b-a)
            w = (b-a)/1000
            u, v = 1/(1-s), 1/s
            z = exp(-abs(u-v))
            y = (1 if u >= v else z)/(1+z)
            g = (stop-start)*z/(1+z)**2
            d1 = (u*u+v*v)/w
            d2 = 2*(u**3-v**3)/w**2
            d3 = 6*(u**4+v**4)/w**3
            return (start+(stop-start)*y, g*d1, g*(d2+(1-2*y)*d1**2),
                    g*(d3+3*(1-2*y)*d1*d2+(1-6*y+6*y*y)*d1**3))
    return parent.C(j/1000), 0., 0., 0.


def geometry(j, r, B):
    C, C1, C2, C3 = jet(j)
    H = B-C*r
    u = C1+C*C+.01*r**4
    du = C2+2*C*C1-.04*r**3*H
    ddu = C3+2*(C1*C1+C*C2)+.12*r*r*H*H-.04*r**4*(1-u)
    A = H*H+r*r
    Z = A-r*r*u
    R = 6*(A+Z)
    E = 24*A*Z
    box = 12*r*r*Z*u+12*r**3*H*du+6*r**4*ddu
    TK = -R-6*C*r*H
    return dict(zip(COLS, (j/1000, r, H, C, R, E, box, r**6, TK)))


def linear(rows, rhs):
    """Solve a small, scaled dense system with partial pivoting."""
    m = [list(a)+[b] for a,b in zip(rows,rhs)]
    for j in range(len(m)):
        idx = max(range(j,len(m)),key=lambda i: abs(m[i][j]))
        m[j],m[idx] = m[idx],m[j]
        pivot = m[j][j]
        assert abs(pivot) > 1.e-12
        m[j] = [x/pivot for x in m[j]]
        for i in range(len(m)):
            if j != i:
                g = m[i][j]
                m[i] = [x-g*y for x,y in zip(m[i],m[j])]
    return [row[-1] for row in m]


def certificate(mode, sample):
    n = len(sample)
    cols = [[1., s['E4']/1.e4, s['boxR']/1.e7] for s in sample]
    if mode != 'conformal':
        for s,c in zip(sample,cols):
            c.append(s['r6'] if mode == 'kinetic' else s['TK']/1000)
    target = [s['R'] for s in sample]
    w = linear([*zip(*cols), target], [0.]*(n-1)+[1.])
    norm = fsum(map(abs,w))
    weights = [v/norm for v in w]
    # With n points and n−1 fit parameters every nonzero component of
    # the unique dual vector fixes the sign of an active residual.
    signs = [1. if v>0 else -1. for v in weights]
    coeff = linear([c+[-u] for c,u in zip(cols,signs)], [-t for t in target])
    floor = coeff.pop()
    assert abs(floor*norm-1.) < 1.e-10
    extra = 0. if mode == 'conformal' else coeff[3]/(1000 if mode == 'K' else 1)
    for s,c,v,u in zip(sample,cols,weights,signs):
        res = s['R'] + fsum(x*y for x,y in zip(c,coeff))
        assert abs(res-u*floor) < 1.e-8
        yield {key:s[key] for key in DUAL[1:7]} | dict(
            mode=mode, weight=v, residual=res, floor=floor, constant=coeff[0],
            euler=coeff[1]/1.e4, box=coeff[2]/1.e7, extra=extra)


def solve(n=40000):
    table,_ = parent.solve(n)
    values = {round(1000*t):geometry(round(1000*t), *state[:2])
              for t,state,_ in table if -.199 <= t <= .5}
    assert len(values)==700
    records = [case for mode,js in POINTS.items()
               for case in certificate(mode, [values[j] for j in js])]
    return list(values.values()), records


def write(name, keys, rows):
    with (ROOT/'data'/name).open('w', newline='') as stream:
        writer = csv.DictWriter(stream, keys, lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)


if __name__ == '__main__':
    data, certs = solve()
    write('cubic-trace.csv', COLS, data)
    write('cubic-trace-certificate.csv', DUAL, certs)
    for mode in POINTS:
        print(mode, next(s['floor'] for s in certs if s['mode']==mode))
