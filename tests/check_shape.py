"""Rational certificates for the displayed lag intervals of Thorne et al. (2025), Table 6."""
import csv
from fractions import Fraction as Q
from pathlib import Path

with (Path(__file__).resolve().parents[1]/'data/lag-shape.csv').open() as stream:
    table = list(csv.DictReader(stream))
assert len(table)==16
a,b,c,d = waves = (5448,6215,7545,8700)
upper_p = Q(c**3-b**3,b**3-a**3)
lower_p = Q(d**3-c**3,c**3-b**3)
for detrend in (0,1):
    for method in ('PyROA','JAVELIN'):
        rows = [r for r in table if r['method']==method and int(r['detrend'])==detrend]
        assert tuple(int(r['angstrom']) for r in rows)==waves
        assert [r['band'] for r in rows]==list('Vriz')
        lo,med,hi = [[Q(r[k]) for r in rows] for k in ('lower','lag','upper')]
        assert all(l<m<h for l,m,h in zip(lo,med,hi))
        if method=='PyROA':
            # p >= 3 requires D2 / D1 >= upper_p.
            # p <= 3 requires D3 / D2 <= lower_p.
            x,y,z=lo[1]-hi[0],hi[2]-lo[1],lo[3]-hi[2]
            assert min(x,y,z)>0 and y<upper_p*x and z>lower_p*y
            print(method,detrend,'incompatible',x,y,z)
        else:
            # Cube monotone quantities to check a p = 4/3 witness exactly.
            scale = Q(23 if detrend else 28)
            for w,l,h in zip(waves,lo,hi):
                assert (1+l/scale)**3 < Q(w,4361)**4 < (1+h/scale)**3
            print(method,detrend,'compatible, scale',scale)
