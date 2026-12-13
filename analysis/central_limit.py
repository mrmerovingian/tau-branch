"""Static qOS. Bounds between the scattered ray and the outgoing central packet.

All inequalities on model constants use rational arithmetic. Tabulated wave
derivatives are numerical comparison values, not certified incident data.
"""
import csv
from decimal import Decimal, ROUND_CEILING, localcontext
from fractions import Fraction as Q
from pathlib import Path

DATA = Path(__file__).resolve().parents[1] / 'data'
K = Q(213, 100)
RA = Q(159, 100)
LOW = Q(1504358, 10**6)
HIGH = LOW + Q(1, 10**6)
GAMMA = Q(8231, 10**5)
POINTS = (1000, 1200, 1600, 2000, 2800, 4000, 6000, 8000, 10000)


def eta_bounds(end, n=64):
    """Rational rectangle bounds for eta(x) from zero to end."""
    scale = 100000
    lower = upper = 0
    for i in range(n+1):
        # Bracket (1+x^2)^(-1/3) by consecutive multiples of 1/scale.
        base = 1 + (end*i/n)**2
        lo, hi = 0, scale+1
        while hi-lo > 1:
            j = (lo+hi)//2
            if base.numerator * j**3 <= base.denominator * scale**3:
                lo = j
            else:
                hi = j
        if i:
            lower += lo
        if i < n:
            upper += hi
    return (lower*end/(n*scale*Q('2.19')), upper*end/(n*scale*Q('2.18')))


def certify():
    f = lambda r: 1-K/r+K/r**4
    g = lambda r: 2*K/r**5-K/(2*r**2)
    assert f(LOW) > 0 > f(HIGH) and HIGH**3 < 4 and f(RA) < 0
    assert GAMMA < g(HIGH) < g(LOW) < Q('.08232')
    # f''/4 decreases on [r_-,RA]. Integrate the logistic comparison.
    c = Q('.62')
    assert K*(10-LOW**3)/(2*LOW**6) < c
    z0 = RA-LOW
    assert c*z0 < GAMMA and z0/(1-c*z0/GAMMA) < Q('.25')
    assert RA**3 < 5 and (4*K/2)*(Q('.25')+1/GAMMA) < 54
    # Time on the central packet and bounds on the physical radius.
    assert Q('2.18')**2 < 9*K/4 < Q('2.19')**2
    assert HIGH**3-1 < Q('1.551')**2 and Q('2.64')**2 < 7
    assert eta_bounds(Q('1.551'))[1] < Q('.61')
    assert eta_bounds(Q('2.64'))[0] > Q('.86')
    assert (1+Q('.61')+Q('.04'))/2 < Q('.86')
    assert K < Q('1.5')**2
    # 3.14 < pi, thus sqrt(4*pi/3)>2.04.
    assert Q('2.04')**2 < 4*Q('3.14')/3
    assert 54*RA/Q('2.04') < 43 and 43+Q('2.5')/Q('2.04') < 45


def comparison():
    with (DATA/'long-tail.csv').open() as stream:
        rows = {(r['model'], int(r['v'])): r['inner_v']
                for r in csv.DictReader(stream) if Decimal(r['h']) == Decimal('.05')}
    with localcontext() as ctx:
        ctx.prec = 55
        def up(x):
            return (x + Decimal('1e-42')).quantize(Decimal('1e-8'), rounding=ROUND_CEILING)
        gamma = Decimal(GAMMA.numerator)/Decimal(GAMMA.denominator)
        for v in POINTS:
            # Work in logarithms to avoid underflow for v=10000.
            damping = gamma*v/Decimal(10).ln()
            bound = Decimal(45).log10()-damping
            row = dict(v=v, log10_psi_bound=up(Decimal(43).log10()-damping),
                       log10_field_bound=up(bound))
            for model in ('directed', 'sheet'):
                y = rows[model, v]
                row[model] = y
                row[model+'_log10_ratio'] = up(bound-abs(Decimal(y)).log10())
            yield row


if __name__ == '__main__':
    certify()
    rows = list(comparison())
    with (DATA/'central-limit.csv').open('w', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)
    print('Проверены оценки статической геометрии и записаны', len(rows), 'срезов.')
