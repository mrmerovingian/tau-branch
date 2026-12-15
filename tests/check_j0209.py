"""Offline checks independent of analysis/j0209.py."""
import csv
from math import expm1, fsum, log, log10, pi, sqrt, isclose
from pathlib import Path

data = Path(__file__).resolve().parents[1]/'data'


def read(suffix):
    with (data/('j0209'+suffix+'.csv')).open() as f:
        return list(csv.DictReader(f))


def close(x,y):
    assert isclose(float(x),float(y),rel_tol=2.e-9,abs_tol=1.e-12), (x,y)


s, a, g = map(read, ('','-apertures','-stars'))
assert len(s)==11 and len(a)==7 and len(g)==102
assert [r['band'] for r in s]==list('grizyYJHK')+['IRAC1','IRAC2']
assert [r['survey'] for r in s]==['PS1']*5+['UKIDSS']*4+['SpIES']*2
for r,ab in zip(s,[21.0444,20.2662,19.6964,19.4376,19.3073,19.496,18.748,18.781,18.210]):
    close(-2.5*log10(float(r['flux'])/3631000),ab)
    close(float(r['mag'])+float(r['abadd']),ab)
    close(float(r['err'])/float(r['flux']),float(r['magerr'])*log(10)/2.5)
for i in (1,2):
    for k,field in (('flux','f'),('err','e')):
        close(s[i+8][k],a[1][field+str(i)])
assert [r['aperture'] for r in a]==list('123456')+['AUTO']
# Midpoint rule in Mpc and the flux corresponding to a constant nu*F_nu.
z = .786
n = 32768
dl = 299792.458/67.66*(1+z)*z/n*fsum(
    1/sqrt(1+.30966*((1+z*(j+.5)/n)**3-1)) for j in range(n))
def limit(micron):
    return 10**45.13/(4*pi*(dl*3.085677581491367e24)**2)/(2.99792458e14/micron)*1.e26
for r,ch1,ch2 in zip(a,[618.96,621.3,616.49,621.66,626.65,643.65,591.11],
                     [923.85,924.21,932.9,939.88,937.14,923.56,876.76]):
    for b,u,w in [('1',ch1,3.55),('2',ch2,4.493)]:
        close(float(r['f'+b])*1000,u)
        close(r['x'+b],u/1000/limit(w))
        assert float(r['x'+b])>1
assert {(int(r['Tmin']),int(r['k'])) for r in g}=={
    (t,k) for t in range(2000,4501,50) for k in [0,2]}

def intensity(w,t):
    nu = 299792458.*(1+z)/(w*1.e-6)
    return nu**3/expm1(6.62607015e-34*nu/(1.380649e-23*t))

for k in (0,2):
    previous = 1.
    for r in (row for row in g if int(row['k'])==k):
        t = int(r['Tmin'])
        upper = 3631000*10**((k*.035-18.21)/2.5)*intensity(4.493,t)/intensity(2.201,t)
        need = (924.21-k*3.7176)/1000-limit(4.493)
        close(r['need'],need)
        close(r['upper'],upper)
        close(upper*10**(.4*float(r['delta'])),need)
        assert previous>upper>0 and (t>2500 or upper>=need) and (t<3000 or upper<need)
        previous = upper
print('J0209: 11 bands, 7 SpIES extractions, 102 conditional stellar bounds checked')
