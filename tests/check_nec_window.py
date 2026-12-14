"""Check the rational certificate using a different compactification and quadrature."""
import csv
import math
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/'analysis'))
from nec_window import certificate, outward

K, L = 1.8078, .05317
C = K+L


def potential(r):
    return L*r*r + K/r - C/r**4


def bisect(func, l, r):
    assert func(l) < 0 < func(r)
    for _ in range(65):
        x = (l+r)/2
        if func(x) > 0:
            r = x
        else:
            l = x
    return (l+r)/2


R = bisect(lambda a: potential(a)-1, 1.7, 1.9)


def integrate(h, n=1024):
    # A = R/z² on 0 < z <= 1, composite four-point Gauss quadrature.
    xs = (.3399810435848563, .8611363115940526)
    ws = (.6521451548625461, .3478548451374539)
    f, g = [], []
    for i in range(n):
        for x, w in zip(xs, ws):
            for direction in (-1, 1):
                z = (i+.5*(1+direction*x))/n
                argument = potential(R/z**2)-h
                value = w/(z*math.sqrt(argument)*n)
                f.append(value)
                g.append(.5*value/argument)
    return math.fsum(f), math.fsum(g)


def width(h):
    if h == 0:
        return 2.
    u = math.sqrt(abs(h))
    return 2*(math.asin(u) if h > 0 else math.asinh(u))/u


def check():
    with (ROOT/'data'/'nec-window.csv').open() as stream:
        rows = list(csv.DictReader(stream))
    exact = certificate()
    assert len(rows) == len(exact) == 25
    last = {'slope': 0, 'nec': .796576}
    for r, source in zip(rows, exact):
        for key, value in source.items():
            assert r[key] == (value if key == 'kind' else
                              outward(value, key.endswith(('high', 'upper'))))
        a, b = float(r['h_low']), float(r['h_high'])
        kind = r['kind']
        j, dj = integrate(a)
        if kind == 'point':
            assert a == b
            for key, v in [('J', j), ('B', width(a)), ('gap', j-width(a))]:
                assert float(r[key+'_lower']) <= v <= float(r[key+'_upper'])
        else:
            assert last[kind] == a < b
            last[kind] = b
            if kind == 'slope':
                db = (1/math.sqrt(1-b)-width(b)/2)/b
                assert dj > float(r['dJ_lower']) > float(r['dB_upper']) > db
            else:
                assert j > float(r['J_lower']) > float(r['B_upper']) >= width(b)
                assert float(r['gap_lower']) > .132
    assert last['nec'] == last['slope'] == .99953
    hs = potential(((K+math.sqrt(K*K-32*L*C))/(4*L))**(1/3))
    hn = potential((2*C/K)**(1/3))
    assert .796576257994 < hn < .796576257995
    assert .999521131871 < hs < .999521131872
    assert integrate(hn)[0]-width(hn) > .2939
    for h in (-100., -2., -.5, -.01):
        assert integrate(h)[0] < width(h)
    zero = bisect(lambda h: integrate(h, 64)[0]-width(h), .5, .6)
    assert .5770680 < zero < .5770682
    print('Проверены 25 строк. Независимый порог', format(zero, '.12f'))


if __name__ == '__main__':
    check()
