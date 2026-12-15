"""Check the analytic margins and the independent optical/curvature integrals."""
import csv
from fractions import Fraction as Q
from math import exp, isclose, sqrt
from pathlib import Path
import sys

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from analysis.balance import D0, H, SC, STAR, TAGS, ray

# 0.524 < D0 < 0.525. Bound exp(x) by a geometric majorant of the tail.
def exp_hi(x):
    p = Q(1)
    v = p
    for j in range(1,9):
        p *= x/j
        v += p
    return v+p*x/(9-x)

d,e = Q(524,1000), Q(525,1000)
assert d*d < Q(65,100)**3 < e*e
assert exp_hi(Q(15,100)/d)<Q(4,3)
assert exp_hi(Q(2,5))<Q(3,2)
# exponent of a0 <= 0.01/(D0−0.03) by symmetry
a = exp_hi(Q(1,100)/(d-Q(3,100)))
assert a < Q(1021,1000)
z = 1+(Q(1,2)-Q(7,100)*a)/(2*e)
assert z>Q(7,5)
z = Q(7,5)
assert Q(3,8)*(z*z*Q(88,3)-2/z**2)>21
assert Q(3,8)*(z*z*Q(88,3)-2/z**2)<22

peak = 0
with (ROOT/'data/balance.csv').open() as f:
    data = list(csv.DictReader(f))
assert [int(r['tag']) for r in data]==list(TAGS)
for record in data:
    tag = int(record['tag'])
    r = ray(tag,512)
    light = ray(tag,128)
    for key,value in r.items():
        assert abs(value-float(record[key]))<3e-9, (tag,key)
    assert r['residual'] < 1e-10 and r['residual'] < light['residual']/100
    assert r['flux']<-21 and 4.001<r['r_i']<4.08
    # Dust subinterval, using only the two endpoint expansions.
    ui = -r['Y5']*(2/r['z5']**2+1/(D0*r['z5']**3))
    uf = -r['Y0']*(1/r['x0']+1/D0)
    assert isclose(r['dust']+r['dust_cost'],ui-uf,abs_tol=1e-10,rel_tol=0)
    assert isclose(r['layer']+r['layer_cost'],-1/r['r_surface']-ui,abs_tol=1e-10,rel_tol=0)
    assert r['tail_cost']>0 and isclose(r['x_inf']+SC,r['x'])
    if tag==20:
        assert r['Y5']>.375 and r['z5']>1.4
        assert -51.710766<r['flux']<-51.710765
        assert sum(r[k] for k in ('dust_cost','stop_cost','rise_cost','tail_cost'))>21
    peak=max(peak,r['residual'])
print('6 ingoing rays, 128/256/512 steps, analytic margin > 21. Peak residual at 512:',peak)
