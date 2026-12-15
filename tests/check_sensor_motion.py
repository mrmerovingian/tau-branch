"""Verify redshift by integrating the speed ODE in log scale factor."""
import csv
from math import atanh,log,sinh
from pathlib import Path
from fractions import Fraction as F

v=F(581,10000)
upper=F(1,25)
z=F(33,32)
zi=F('1.49999')
assert v*v*z*z<upper**2*((1-v*v)*zi**2+v*v*z*z)
assert float(v)*299792.458<17418
with (Path(__file__).resolve().parents[1]/'data/sensor-motion.csv').open() as fp:
    rows=[{k:float(v) for k,v in r.items()} for r in csv.DictReader(fp)]
assert len(rows)==533
def rhs(x):
    return -x*(1-x**2)
for r in rows:
    assert zi<r['zi']<=1.5
    assert .79<r['z']<=33/32
    assert abs(r['site']-r['H0']*r['clock']*r['radius'])<1e-10
    assert abs(r['delta']+1-r['clock']*r['H0']/r['H'])<2e-14
    x=float(v)
    ds=log(r['zi']/r['z'])/128
    for _ in range(128):
        a=rhs(x)
        b=rhs(x+ds*a/2)
        c=rhs(x+ds*b/2)
        d=rhs(x+ds*c)
        x+=ds*(a+2*b+2*c+d)/6
    assert abs(x-r['max_speed'])<3e-13 and 0<x<.04
    assert abs(sinh(atanh(x))/r['z']-sinh(atanh(v))/r['zi'])<4e-13
    if r['pico']==190 and r['s']==1:
        assert round(r['max_kms'])==11364
        assert round(100*r['change'],2)==-34.76
        assert round(r['delta']*100,2)==-23.24
print('533 free flights, redshift equation and areal rates verified')
