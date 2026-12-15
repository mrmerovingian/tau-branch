"""Check the exterior certificate and both tables on independent null rays.

The numerical reference integrates r² by three-stage Gauss collocation
during the pulse. Outside it we invert the Schwarzschild first integral.
"""
import csv
import sys
from collections import defaultdict
from fractions import Fraction as Q
from math import ceil, exp, log, sqrt
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from analysis import expansion, exterior


def rows(name):
    with (ROOT / 'data' / (name + '.csv')).open() as stream:
        return list(csv.DictReader(stream))


def check_core():
    result = expansion.proof()
    scale = expansion.S
    d = Q(result['d'].hi, scale)
    rem = Q(result['tail'].hi, scale)
    assert Q(1, 2)+d < Q('1.445') and rem < Q('0.2') and d+rem < Q('1.145')
    speed = Q('1.005')
    assert Q('1.445') + speed*Q('0.2') == Q('1.646') < Q('1.647')
    assert Q('1.647') + speed*Q('1.145') == Q('2.797725') < Q('2.799') < Q('2.8')


def zero(fn, left, right):
    assert fn(left) <= 0 <= fn(right)
    for _ in range(56):
        mid = (left+right)/2
        if fn(mid) < 0:
            left = mid
        else:
            right = mid
    return (left+right)/2


def primitive(r):
    return 2*r + log(r-0.1)/5


def radius(v, v0, r0):
    target = primitive(r0) + (v-v0)
    return zero(lambda r: primitive(r)-target, 0.1000001, 6.)


def surface(h5):
    # v = r on the initial surface. The root is unique since P'(r) > 2.
    return zero(lambda r: primitive(r)-r+5-primitive(h5), 0.1000001, 5.)


def same(a, b):
    """Allow roundoff between platforms when checking regenerated CSV floats."""
    return abs(a-b) < 3e-14


def mu(v, b):
    if v <= 5:
        return 0.1
    if v >= 5.5:
        return b
    x = 2*(v-5)
    f, g = exp(-1/x), exp(-1/(1-x))
    return (b*f + 0.1*g)/(f+g)


P = sqrt(15)
C = (0.5-P/10, 0.5, 0.5+P/10)
GAUSS = ((5/36, 2/9-P/15, 5/36-P/30),
         (5/36+P/24, 2/9, 5/36-P/24),
         (5/36+P/30, 2/9+P/15, 5/36))
R5 = radius(5., 1., 1.)


def pulse(b, reverse=False, n=200):
    """Integrate y'=sqrt(y)-mu, y=r². Return samples at v=5+j/100."""
    assert n % 50 == 0
    r = b if reverse else R5
    y = r*r
    start, h = (5.5, -0.5/n) if reverse else (5., 0.5/n)
    path = [r]
    for i in range(n):
        masses = [mu(start+(i+c)*h, b) for c in C]
        rates = [sqrt(y)-m for m in masses]
        for _ in range(8):
            p, q, s = rates
            rates = [sqrt(y+h*(a*p+b1*q+c*s))-m for (a, b1, c), m in zip(GAUSS, masses)]
        assert max(abs(x-z) for x, z in zip(rates, (p, q, s))) < 1e-13
        y += h*(5*rates[0] + 8*rates[1] + 5*rates[2])/18
        assert y > 4
        if (i+1) % (n//50) == 0:
            path.append(sqrt(y))
    return path[::-1] if reverse else path


def certify():
    proof = exterior.proof()
    threshold = zero(lambda b: b-pulse(b)[-1], 3., 3.05)
    assert 3.0074 < threshold < 3.0075
    values = dict(x5=R5, gap_left=pulse(3.0074)[-1]-3.0074,
                  gap_right=pulse(3.0075)[-1]-3.0075, ray=pulse(4.)[-1],
                  h5=pulse(4., True)[0])
    assert proof.keys() == values.keys()
    for key, value in values.items():
        lo, hi = proof[key].pretty()
        assert lo <= value <= hi, (key, lo, value, hi)
    assert 2.9648 < values['ray'] < 2.9651
    assert 2.8222 < surface(values['h5']) < 2.8224
    assert abs(surface(pulse(threshold, True)[0])-1) < 2e-12
    return threshold


def check_tables(threshold):
    main = rows('exterior')
    traces = rows('exterior-rays')
    assert len(main) == 47 and len(traces) == 3497
    saved = defaultdict(list)
    for row in traces:
        key = float(row['B']), row['kind']
        saved[key].append(tuple(float(row[k]) for k in ('v', 'r', 'mu')))

    selected = (3., 3.1, 3.5, 4., 4.5)
    last_r, last_s, last_gap = 4., 0., 1.
    count = 0
    max_table = max_ray = 0.
    for j, row in enumerate(main, 50):
        b = j/20
        assert Q(row['B']) == Q(j, 20) and Q(row['ratio']) == Q(j, 2)
        forward, back = pulse(b), pulse(b, True)
        for a, c in ((forward, pulse(b, False, 100)), (back, pulse(b, True, 100))):
            assert max(abs(x-y) for x, y in zip(a, c, strict=True)) < 2e-12

        end, h5 = forward[-1], back[0]
        hit = surface(h5)
        assert end < last_r and hit > last_s and end-b < last_gap
        last_r, last_s, last_gap = end, hit, end-b
        inside = b > threshold
        assert inside == (end < b) == (h5 > R5) == (hit > 1) == bool(row['horizon'])
        assert all((y > x) == inside for x, y in zip(forward, back, strict=True))
        assert abs(radius(5., hit, hit)-h5) < 2e-14
        for v, r in exterior.trajectory(b):
            if v <= 5:
                assert abs(primitive(r)-primitive(1.)-(v-1)) < 1e-12
        recorded = tuple(float(row[k]) if row[k] else '' for k in
                         ('B', 'ratio', 'outgoing', 'gap', 'horizon'))
        assert all(x == y or (x != '' and y != '' and same(x, y))
                   for x, y in zip(recorded, exterior.summary(b), strict=True))
        errors = [abs(recorded[2]-end), abs(recorded[3]-(end-b))]
        if inside:
            count += 1
            assert 1 < hit < h5 < 5 and 0.1 < hit < b
            for v, r in exterior.horizon(b):
                if v <= 5:
                    assert abs(primitive(r)-primitive(h5)-(v-5)) < 1e-12
            errors.append(abs(recorded[4]-hit))
        max_table = max(max_table, *errors)
        assert max(errors) < 1e-12, (b, errors)
        if b not in selected:
            continue
        for name in ('boundary', 'horizon'):
            is_horizon = name == 'horizon'
            if is_horizon and not inside:
                continue
            table = saved.pop((b, name))
            model = exterior.horizon(b, 100) if is_horizon else exterior.trajectory(b, 100)
            if is_horizon:
                expected = [hit] + [i/100 for i in range(ceil(100*hit), 551)]
            else:
                expected = [i/100 for i in range(100, 551)]
            for (v, x, m), (code_v, code_x), t in zip(table, model, expected, strict=True):
                assert same(v, code_v) and same(x, code_x) and same(m, exterior.mass(code_v, b))
                assert abs(m-mu(v, b)) < 8e-15
                if t <= 5:
                    ref = radius(t, 5., h5) if is_horizon else radius(t, 1., 1.)
                else:
                    ref = (back if is_horizon else forward)[round(100*(t-5))]
                err = max(abs(x-ref), abs(v-t))
                max_ray = max(max_ray, err)
                assert err < 4e-9, (b, name, t, err)
                if t == expected[0]:
                    assert v == x
                else:
                    assert x < v
                if is_horizon:
                    assert x >= m-2e-12
    assert not saved and count == 36
    print(f'OK: 47 pulse masses, 36 horizon intersections, 3497 ray rows, Bcrit={threshold:.11f}')
    print(f'Max errors: table {max_table:.3g}, rays {max_ray:.3g}')


if __name__ == '__main__':
    check_core()
    check_tables(certify())
