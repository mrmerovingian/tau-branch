"""Independent zeros, derivatives, pressure and scaling checks."""
import csv
from decimal import Decimal as D, localcontext
from fractions import Fraction as Q
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'analysis'))
from degenerate import OUT, Interval, certificate, lower_bound, mass_scan


def check():
    k, h = D('2.13'), D('1e-12')
    a_box, b_box, c_box, rho_min, nec_min, strong, dominant = certificate()
    assert rho_min > Q(5, 100000) and nec_min > Q(1, 100000)
    # (t-1/2)^2 has zero minimum at an endpoint of the subdivided pieces.
    assert lower_bound([Interval('0.25'), Interval(-1), Interval(1)]) == 0

    def newton(x):
        for _ in range(10):
            x -= (x**4-k*x**3+k)/(4*x**3-3*k*x**2)
        return x

    a, b = newton(D('1.5')), newton(D('1.7'))
    assert a_box.lo < Q(a) < a_box.hi and b_box.lo < Q(b) < b_box.hi
    assert a**4 < 3*k < b**4

    def f(r, dm=0):
        # Evaluate in reciprocal radius, independently of the mass scan.
        t = 1/r
        p = (1-a*t)**2
        q = p + a**6/((a-1)**2*25)*t**6*(1-t)**2
        return (1-k*t+k*t**4)*p/q - 2*dm*t

    def stress(r, dm=0):
        slope = (f(r+h, dm)-f(r-h, dm))/(2*h)
        d2 = (f(r+h, dm)+f(r-h, dm)-2*f(r, dm))/h**2
        return 1-f(r, dm)-r*slope, r*slope+r*r*d2/2

    cubic = (f(a-h)-f(a+h))/(2*h**3)
    assert c_box.lo < Q(cubic) < c_box.hi
    assert f(a-h) > 0 > f(a+h) and f(b-h) < 0 < f(b+h)
    assert f(D(1)) == 1
    for r, boxes in [(D(20)/13, strong), (D(10)/7, dominant)]:
        for value, bound, shifted in zip(stress(r), boxes, stress(r, D('.001'))):
            assert bound.lo < Q(value) < bound.hi and abs(value-shifted) < D('1e-21')

    assert b'\r' not in OUT.read_bytes()
    with OUT.open(encoding='utf-8') as file:
        rows = list(csv.DictReader(file))
    assert len(rows) == 14
    assert [D(r['delta_M']) for r in rows] == [D(0)]+[D(10)**i for i in range(-15, -2)]
    old = None
    for raw, expected in zip(rows, mass_scan()):
        assert raw.keys() == expected.keys()
        assert all(raw[k] == (format(v, '.18g') if v != '' else '') for k,v in expected.items())
        data = {k:D(v) for k,v in raw.items() if v}
        dm = data['delta_M']
        rm, rp = data['r_minus'], data['r_plus']
        g, gp = data['g_minus'], data['g_plus']
        assert abs(f(rm, dm)) < max(g, D('1e-30'))*D('2e-17')
        assert abs(f(rp, dm)) < D('1e-17')
        assert abs((f(rp+h, dm)-f(rp-h, dm))/(4*h)-gp) < D('1e-15')
        if not dm:
            assert g == data['shift_minus'] == 0 and raw['redshift_time'] == ''
        else:
            assert rm < old[0] and rp > old[1] and g > old[2]
            assert abs((f(rm-h, dm)-f(rm+h, dm))/(4*h)/g-1) < D('1e-10')
            assert abs(g*data['redshift_time']-1) < D('1e-16')
            assert abs(data['shift_minus']-(rm-a)) < D('1e-17')
            x = -data['shift_asymptotic']
            assert abs(a*cubic*x**3/(2*dm)-1) < D('1e-16')
            assert abs(3*cubic*x*x/(2*data['g_asymptotic'])-1) < D('1e-16')
            if dm <= D('1e-12'):
                assert abs(g/data['g_asymptotic']-1) < D('0.0004')
        old = rm, rp, g


if __name__ == '__main__':
    with localcontext() as ctx:
        ctx.prec = 72
        check()
    print('degenerate OK')
