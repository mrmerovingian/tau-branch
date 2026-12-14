"""Rational bounds on the causal window of the homogeneous curved sphere."""
import csv
from fractions import Fraction as Q
from math import isqrt
from pathlib import Path


K = Q('1.8078')
L = Q('.05317')
C = K + L
ROOT_SCALE = 10**14
SQRT_SCALE = 10**16
DEST = Path(__file__).resolve().parents[1] / 'data' / 'nec-window.csv'
FIELDS = ('kind', 'h_low', 'h_high', 'J_lower', 'J_upper', 'B_lower',
          'B_upper', 'gap_lower', 'gap_upper', 'dJ_lower', 'dB_upper')
SLOPES = ('0', '.2', '.4', '.6', '.75', '.85', '.92', '.96', '.98', '.99', '.99953')
POINTS = ('0', '.2', '.4', '.5', '.5770680', '.5770682', '.6', '.7',
          '.75', '.796576', '.8', '.85', '.9')


def bracket(func, left, right):
    """Enclose a root where func crosses from negative to positive."""
    a, b = (int(Q(x)*ROOT_SCALE) for x in (left, right))
    assert func(Q(a, ROOT_SCALE)) < 0 < func(Q(b, ROOT_SCALE))
    while b-a > 1:
        m = (a+b)//2
        if func(Q(m, ROOT_SCALE)) < 0:
            a = m
        else:
            b = m
    return Q(a, ROOT_SCALE), Q(b, ROOT_SCALE)


def square_root_floor(t):
    return isqrt(t.numerator*SQRT_SCALE**2//t.denominator)


def potential(r):
    return L*r*r+K/r-C/r**4


def geometry():
    # Descartes' rule gives at most three positive roots of 1 - V.
    for r, sign in [('1.83', 1), ('1.831', -1), ('2.08', 1), ('2.30', -1)]:
        assert sign*(1-potential(Q(r))) > 0
    a, b = bracket(lambda y: 1-potential(1/y), '.546', '.547')
    assert Q('1.83') < 1/b < 1/a < Q('1.831')
    # First stationary point of V lies between horizons, the second at the station.
    critical = lambda r: 2*L*r**6-K*r**3+4*C
    assert critical(Q('1.831')) > 0 > critical(Q('2.039'))
    u, v = bracket(critical, '2.15', '2.16')
    hs = (L*u*u+K/v-C/u**4, L*v*v+K/u-C/v**4)
    r, s = bracket(lambda z: K*z**3-2*C, '1.27', '1.28')
    hn = (L*r*r+K/(2*s), L*s*s+K/(2*r))
    assert Q('.796576257994') < hn[0] < hn[1] < Q('.796576257995')
    assert Q('.999521131871') < hs[0] < hs[1] < Q('.999521131872')
    return (a, b), hn, hs


def polynomial(y, h):
    return L-h*y*y+K*y**3-C*y**6


def simpson(func, upper, n):
    """Integral of 1/sqrt(func) on [0,upper], including the fourth-derivative error."""
    assert n > 0 and n % 2 == 0
    dx = upper/n
    total = 0
    minimum = Q(1)
    for j in range(n+1):
        p = func(j*dx)
        minimum = min(minimum, p)
        weight = 1 if j in (0, n) else (4 if j % 2 else 2)
        total += weight*square_root_floor(1/p)
    # Linear interpolation error: |p''| dx²/8 <= dx².
    minimum -= dx*dx
    assert minimum > 0
    factor = Q(1, 1)/minimum
    root = Q(square_root_floor(factor)+1, SQRT_SCALE)
    fourth = root*(105*factor**4+360*factor**3+384*factor**2+105*factor)
    error = upper*dx**4*fourth/180
    lower = total*dx/(3*SQRT_SCALE)
    return lower-error, lower+upper/SQRT_SCALE+error


def values(h, y, n=2048):
    assert 0 <= h <= Q('.9')
    lo, hi = simpson(lambda t: polynomial(t, h), y[0], n)
    # For this range, P >= L - h*y² + K*y³ - C*y⁶ stays above .01
    # on the short remaining interval by direct endpoint bounds.
    assert L-h*y[1]**2+K*y[0]**3-C*y[1]**6 > Q('.01')
    hi += 10*(y[1]-y[0])
    bl, bu = simpson(lambda t: 1-h*t*t, Q(1), n)
    return dict(h_low=h, h_high=h, J_lower=lo, J_upper=hi, B_lower=2*bl,
                B_upper=2*bu, gap_lower=lo-2*bu, gap_upper=hi-2*bl)


def slope_bounds(left, right, y, n=256):
    """Monotonicity of each derivative turns two endpoints into an interval bound."""
    dx = y[0]/n
    prev = L
    total = 0
    for j in range(n):
        nxt = polynomial((j+1)*dx, left)
        cap = max(prev, nxt)+dx*dx
        # Integrate the numerator y²/2 exactly on this cell.
        total += (3*j*j+3*j+1)*square_root_floor(1/cap**3)
        prev = nxt
    lower = total*dx**3/(6*SQRT_SCALE)
    u = Q(square_root_floor(1-right), SQRT_SCALE)
    upper = 1/(u*(1+u))-Q(1, 6)
    assert lower > upper
    return dict(h_low=left, h_high=right, dJ_lower=lower, dB_upper=upper)


def certificate():
    y, hn, hs = geometry()
    # Absolute derivative bounds for both radicands through order four.
    r = Q('.55')
    assert y[1] < r and hs[1] < Q(SLOPES[-1]) < 1
    assert max(3*K*r**2, 2*r+6*C*r**5) < 2
    assert max(6*K*r, 2+30*C*r**4) < 8
    assert max(6*K, 120*C*r**3) < 40 and 360*C*r*r < 210
    ranges = list(map(Q, SLOPES))
    assert ranges[-2] < hs[0] and Q('.796576') < hn[0] < hn[1] < Q('.9')
    slopes = [slope_bounds(l, r, y) for l, r in zip(ranges, ranges[1:])]
    nodes = {a: values(Q(a), y) for a in POINTS}
    # For negative h, use convexity down to -1/2 and the asinh comparison below it.
    assert nodes['0']['J_upper'] < Q(11, 6)
    assert K > C*r**3 and r*r < 6*L
    assert nodes['.5770680']['gap_upper'] < 0 < nodes['.5770682']['gap_lower']
    early, late = nodes['.796576'], nodes['.9']
    assert early['gap_lower'] > Q('.2939')
    # Also certify the NEC obstruction directly, independently of slope bounds.
    nec = []
    for start, end, b in [(early, Q('.9'), late['B_upper']),
                          (late, ranges[-1], Q(22, 7))]:
        gap = start['J_lower']-b
        assert gap > Q('.132')
        nec.append(dict(h_low=start['h_low'], h_high=end, J_lower=start['J_lower'],
                        B_upper=b, gap_lower=gap))
    return ([dict(kind='point', **row) for row in nodes.values()]
            + [dict(kind='slope', **row) for row in slopes]
            + [dict(kind='nec', **row) for row in nec])


def outward(q, upper):
    scale = 10**12
    x = -((-q*scale)//1) if upper else (q*scale)//1
    return ('-' if x < 0 else '')+str(abs(x)//scale)+'.'+str(abs(x)%scale).zfill(12)


if __name__ == '__main__':
    rows = certificate()
    with DEST.open('w', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=FIELDS, lineterminator='\n')
        writer.writeheader()
        for row in rows:
            writer.writerow({k: v if k == 'kind' else outward(v, k.endswith(('upper', 'high')))
                             for k, v in row.items()})
    print('Проверены границы и записано строк:', len(rows))
