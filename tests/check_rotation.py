"""Independent high-precision bounds. The witness margin is checked with rationals."""
import csv
from decimal import Decimal, getcontext
from fractions import Fraction as F
from itertools import product
from pathlib import Path

getcontext().prec=48
root=Path(__file__).resolve().parents[1]/'data'
with (root/'stokes-observed.csv').open() as stream:
    spec=[r for r in csv.DictReader(stream) if r['band']=='5000-7000']
used={k:set() for k in [0,1,2,5]}
with (root/'stokes-rotation.csv').open() as stream:
    for r in csv.DictReader(stream):
        k=int(r['angle'])
        ids=[int(r[v]) for v in 'abc']
        assert len(set(ids))==3 and used[k].isdisjoint(ids)
        used[k].update(ids)
        assert all(0<=i<389 and spec[i]['cycle']==r['cycle'] for i in ids)
        x,y=([100*F(spec[i][key]) for i in ids] for key in ['q','u'])
        radius=[]
        for a,b in zip(x,y):
            norm=a*a+b*b
            bound=F((Decimal(norm.numerator)/Decimal(norm.denominator)).sqrt())+F(1,10**20)
            assert bound**2>=norm
            radius.append(F(1,20)+F(44*k,1260)*bound)
        det=(x[1]-x[0])*(y[2]-y[0])-(x[2]-x[0])*(y[1]-y[0])
        for signs in product([-1,1],repeat=3):
            e=[a*b for a,b in zip(radius,signs)]
            def cross(a,b):
                return (a[1]-a[0])*(b[2]-b[0])-(a[2]-a[0])*(b[1]-b[0])
            assert det*det>cross(x,e)**2+cross(y,e)**2
counts=[len(v)//3 for v in used.values()]
assert counts==[79,71,57,33]
print('Ten separate lines plus per-exposure angle uncertainty',counts)
