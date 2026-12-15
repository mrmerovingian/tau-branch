"""Earliest outgoing characteristic of the exact outer solution.

The plot uses the zero-shifted plateau of parent.py and the initial data
in parent-ends.csv. The interval certificate is independent of that CSV.
"""
import csv
from math import fsum, log
from pathlib import Path

if __package__:
    from .expansion import cut, cut_edge
    from .exterior import step
    from .quantum import ONE, Box, S
else:
    from expansion import cut, cut_edge
    from exterior import step
    from quantum import ONE, Box, S


DATA = Path(__file__).resolve().parents[1]/'data'
MODES = ('early', 'late', 'smooth', 'anchor')
A = .1


def start(mode, x):
    if mode == 'early':
        return x, x+A*log((x-A)/(1-A))
    if mode == 'late':
        return x, x
    if mode == 'anchor':
        return 1., 1.
    assert mode == 'smooth' and A < x < .25
    # dnu/dx=1+0.1*(1-S(2x-0.5))/(x-0.1), nu(1)=1.
    n = 2048
    avg = fsum((1 if k in (0, n) else (4 if k % 2 else 2))
               *cut(k/n)/(.15+.5*k/n) for k in range(n))/(6*n)
    return x, x-A*(log(.15/(x-A))+avg)


def at_five(x, nu):
    # The exact Schwarzschild integral up to the first incoming shell.
    low, high = x, x+(5-nu)/2
    for _ in range(54):
        mid = (low+high)/2
        residual = nu+2*(mid-x)+2*A*log((mid-A)/(x-A))-5
        if residual < 0:
            low = mid
        else:
            high = mid
    return (low+high)/2


def through(y, b, n=200):
    for j in range(n):
        y = step(5+.5*j/n, y, .5/n, b)
    return y


def critical(y):
    low, high = A, 4.8
    for _ in range(44):
        mid = (low+high)/2
        if through(y, mid) > mid:
            low = mid
        else:
            high = mid
    return (low+high)/2


def rows():
    with (DATA/'parent-ends.csv').open(newline='') as stream:
        row, = csv.DictReader(stream)
    edge = 1.02*float(row['Rb'])/float(row['L'])
    for mode in MODES:
        x, nu = start(mode, edge)
        y = at_five(x, nu)
        for j in range(4, 193):
            b = j/40
            end = through(y, b)
            gap = end-b
            bound = 5.5-2*end-2*b*log(gap/b) if gap > 0 else ''
            yield b, x, nu, y, end, gap, bound, mode


def pulse_box(y, b, n=1024):
    """Outward enclosure for radius'=(1-mu/radius)/2 on [5,5.5].

    The proof uses only bounding initial radii and B<=2.35. Increasing
    radius at the start and decreasing B increase the final radius.
    """
    assert S % (2*n) == 0
    step_v = ONE/(2*n)
    prior = ONE/10
    for i in range(1, n+1):
        now = ONE/10+(b-ONE/10)*(1-cut_edge(i*S//n))
        core = Box(y.lo-step_v.hi, y.hi+step_v.hi)
        assert core.lo > 14*S//10
        speed = (1-Box(prior.lo, now.hi)/core)/2
        assert -S < speed.lo <= speed.hi < S
        y += step_v*speed
        prior = now
    return y-b


def proof():
    """Bounds all allowed spacelike graphs, including the shifted layer.
    Given .101<x_e<.1075 (or .1065<x_e<.1075 at D0=0) from access.md.
    Compare the Schwarzschild primitive after exponentiating its log.
    """
    a = ONE/10
    out = {}
    for name, x, y, b in (
        ('shifted', 101*ONE/1000, 1806*ONE/1000, 192*ONE/100),
        ('original', 1065*ONE/10000, 1986*ONE/1000, 210*ONE/100),
    ):
        assert ((y-a)/(x-a)).hi < (5*(5+x-2*y)).exp().lo
        out[name] = pulse_box(y, b)
        assert out[name].lo > 0
    x, y = 1075*ONE/10000, 2229*ONE/1000
    assert (10*(5+x-2*y)).exp().hi < ((y-a).sq()/((1-a)*(x-a))).lo
    out['upper'] = pulse_box(y, 235*ONE/100)
    assert out['upper'].hi < 0
    return out


def main():
    for name, gap in proof().items():
        print(name, gap.pretty())
    records = list(rows())
    for row in records[::189]:
        print(row[-1], 'x0', row[1], 'nu0', row[2], 'threshold', critical(row[3]))
    with (DATA/'access.csv').open('w', newline='') as stream:
        wr = csv.writer(stream, lineterminator='\n')
        wr.writerow('B x0 nu0 y5 y55 gap cut mode'.split())
        wr.writerows(records)


if __name__ == '__main__':
    main()
