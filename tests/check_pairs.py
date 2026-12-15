"""Check paired spectra using an explicit rational multiplicative line."""
import csv
from collections import defaultdict
from decimal import Decimal as D, localcontext
from fractions import Fraction as F
from math import gcd
from pathlib import Path


DATA = Path(__file__).resolve().parents[1]/'data'
CENTRES = {
    'raw': (5250, 5650, 6000, 6350, 6750),
    'air': (5250, 5650, 6000, 6350, 6670),
    'agn': (5305, 5520, 5900, 6360, 6750),
    'both': (5305, 5520, 5900, 6360, 6620),
    'shift_raw': (5150, 5450, 5850, 6300, 6750),
    'shift_air': (5150, 5450, 5850, 6300, 6670),
    'shift_agn': (5145, 5500, 5900, 6360, 6750),
    'shift_both': (5145, 5500, 5900, 6360, 6620),
    'hb': (5250, 5520, 6025, 6350, 6750),
    'o2b': (5250, 5650, 6000, 6350, 6670),
}


def table(name):
    with (DATA/(name+'.csv')).open() as src:
        return list(csv.DictReader(src))


def seconds(row):
    h,m,s = map(int, row['ut'].split(':'))
    return 3600*h+60*m+s


def check(row, x, y):
    lower, upper = (F(row[k])/100 for k in ('lower', 'upper'))
    assert 0 < lower < upper < 1 and upper-lower == F(1,10**11)
    i,j,k = (int(t)-1 for t in row['bands'])
    assert 0 <= i < j < k <= 4
    # Lower: the two secant-slope intervals for the listed triple are disjoint.
    m,n = x[j]-x[i], x[k]-x[j]
    m,n = m//gcd(m,n), n//gcd(m,n)
    box = ((1+lower)/(1-lower))**2
    u,v = y[j]/y[i], y[k]/y[j]
    assert (u/box)**n > (v*box)**m or (v/box)**m > (u*box)**n
    # Upper: propose a line in log space, then prove all five inequalities
    # exactly, without any assumption on the accuracy of exp or ln.
    unit = gcd(*(b-x[0] for b in x))
    with localcontext() as ctx:
        ctx.prec = 24
        z = [(D(r.numerator)/D(r.denominator)).ln() for r in y]
        beta = (z[k]-z[i])/(x[k]-x[i])
        offset = (z[i]+z[j]-beta*(x[i]+x[j]-2*x[0]))/2
        p, q = F(offset.exp()), F((unit*beta).exp())
    factor = (1+upper)/(1-upper)
    for b,r in zip(x,y):
        assert r/factor < p*q**((b-x[0])//unit) < r*factor


def main():
    dates = defaultdict(list)
    for row in table('stokes-flux'):
        dates[row['date']].append(row)
    assert len(dates) == 290 and sum(map(len, dates.values())) == 298
    pairs = {d: sorted(p,key=seconds) for d,p in dates.items() if len(p) == 2}
    assert len(pairs) == 8
    flux = {(row['mask'],row['idx']): [F(row['I'+b]) for b in '12345']
            for row in table('continuum')}
    seen = set()
    for row in table('pairs'):
        mask, d = row['mask'], row['date']
        a,b = pairs[d]
        assert row['first'] == a['idx'] and row['second'] == b['idx']
        assert a['cycle'] == b['cycle'] == '2'
        assert int(row['seconds']) == seconds(b)-seconds(a)
        for name in ['aperture', 'airmass']:
            assert row[name+'1'] == a[name] and row[name+'2'] == b[name]
        assert (mask,d) not in seen
        seen.add((mask,d))
        ratios = [u/v for u,v in zip(flux[mask,b['idx']], flux[mask,a['idx']])]
        check(row, CENTRES[mask], ratios)
        if mask == 'shift_both':
            assert F('0.0570944') < F(row['lower']) < F(row['upper']) < F('0.2648887')
    assert seen == {(mask,d) for mask in CENTRES for d in pairs}
    print('OK: 8 date pairs, 80 strict lower bounds and 400 rational upper checks')


if __name__ == '__main__':
    main()
