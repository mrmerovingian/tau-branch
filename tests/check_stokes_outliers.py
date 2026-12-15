"""Verify saved triplets without the search code. Exact affine-area obstruction."""
from itertools import product
from fractions import Fraction as F
import csv
from pathlib import Path

data=Path(__file__).resolve().parents[1]/'data'
with (data/'stokes-observed.csv').open() as f:
    points=[(100*F(r['q']),100*F(r['u']),F(r['p_err_pct']))
            for r in csv.DictReader(f) if r['band']=='5000-7000']
assert len(points)==389
used={}
with (data/'stokes-outliers.csv').open() as f:
    for row in csv.DictReader(f):
        ids=[int(row[k]) for k in 'abc']
        k=(row['mode'],row['tolerance'])
        assert len(set(ids))==3 and all(0<=i<len(points) for i in ids)
        taken=used.setdefault(k,set())
        assert taken.isdisjoint(ids)
        taken.update(ids)
        x,y,s=zip(*(points[i] for i in ids))
        area=sum(x[i]*(y[(i+1)%3]-y[i-1]) for i in range(3))
        for signs in product((-1,1),repeat=3):
            e=[signs[j]*F(k[1])*(s[j] if k[0]=='scaled' else 1) for j in range(3)]
            # Twice signed area after replacing one coordinate with projected errors.
            u=sum(e[j]*(x[(j+1)%3]-x[j-1]) for j in range(3))
            v=sum(e[j]*(y[(j+1)%3]-y[j-1]) for j in range(3))
            assert area**2>u*u+v*v
counts={k:len(v)//3 for k,v in used.items()}
assert counts=={('uniform','0.0375'):120,('uniform','0.05'):108,
                ('uniform','0.1'):42,('uniform','0.2'):7,
                ('scaled','2'):86,('scaled','3'):45,('scaled','5'):13,('scaled','10'):2}
print(counts)
