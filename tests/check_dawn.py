"""Independent checks via quadrature, linear AB conversion, forward evolution."""
import csv
from functools import lru_cache
from math import exp, isclose, log, log10, sqrt
from pathlib import Path

DATA = Path(__file__).resolve().parents[1] / 'data'


def table(name):
    with (DATA/('dawn'+name+'.csv')).open() as f:
        return list(csv.DictReader(f))


@lru_cache(None)
def age(z, rad=0.):
    # Substitute a=x^2 for a smooth integrand near the lower bound.
    n=2048
    dx=1/sqrt(1+z)/n
    def f(i):
        x=i*dx
        return 2*x**3/sqrt(rad+.315*x**2+(.685-rad)*x**8)
    return dx/3*(f(n)+sum((4 if i%2 else 2)*f(i) for i in range(1,n)))*3.085677581491367e19/67.4/31557600000000


def eq(a,b,atol=1e-9):
    assert isclose(float(a),float(b),rel_tol=1e-10,abs_tol=atol),(a,b)


def evolution(d,z,z0):
    eq(d['t'],age(z))
    eq(d['dt'],age(z)-age(z0))
    return (age(z)-age(z0))/449.454710948*(1/float(d['eps'])-1)


src=table('-source')
assert len(src)==len(set(x['name'] for x in src))==31
assert sum(float(d['z'])>=7 for d in src)==12
assert sum(d['z_method']=='MgII' for d in src)==1
r=table('')
assert len(r)==len(set((d['name'],d['eps'],d['seed']) for d in r))==186
for i,d in enumerate(r):
    s=src[i//6]
    assert d['name']==s['name']
    eq(d['z'],s['z'])
    eq(d['M1450'],s['M1450'])
    lum=37.33762218958669-.364*float(s['M1450'])
    eq(lum,d['logL'])
    eq(lum-float(s['logL_printed']),d['delta'])
    assert abs(float(d['delta']))<.00583
    z=float(s['z'])
    n=evolution(d,z,20)
    eq(n,d['e_folds'])
    m=10**lum/1.26e38
    eq(m,d['mass_min'])
    eq(float(d['seed_min'])*exp(n),m)
    seed=float(d['seed'])
    for k,dm,dz in [('cap',0,0),('soft_cap',-.3,-.1)]:
        tau=n*(age(z+dz)-age(20))/(age(z)-age(20))
        cap=float(d[k])
        eq(cap*seed*exp(tau*cap),m*10**dm)
        assert (cap>1)==(seed*exp(tau)<m*10**dm)
assert [sum(float(d['cap'])>1 for d in r[i::6]) for i in range(6)]==[0,0,31,0,31,31]
main=r[2::6]
assert sum(float(d['soft_cap'])>1 for d in main)==30
print('Soft exception',next(d['name'] for d in main if float(d['soft_cap'])<=1))
for z in (7.69,7.698):
    print('J1253',z,age(z),float(main[1]['mass_min'])*exp(-9*(age(z)-age(20))/449.454710948))
print('max delta in dex',max(abs(float(d['delta'])) for d in main))
spec=table('-lines')
growth=table('-growth')
assert len(spec)==5
assert len(growth)==len(set((d['cal'],d['line'],d['eps'],d['seed'],d['start']) for d in growth))==90
for i,d in enumerate(growth):
    x=spec[i//18]
    assert (d['line'],d['cal'])==(x['line'],x['calibration'])
    z,z0=float(x['z']),int(d['start'])
    n=evolution(d,z,z0)
    m=10**float(x['logM'])
    eq(d['logM'],x['logM'])
    eq(m*1.26e38*float(d['now']),10**float(x['logL']))
    assert abs(float(x['lambda_printed'])-float(d['now']))<.007
    eq(float(d['seed_min'])*exp(n),m)
    eq(float(d['seed'])*exp(float(d['mean'])*n),m)
    eps=float(d['critical_efficiency'])
    eq(float(d['seed'])*exp((1/eps-1)*float(d['dt'])/449.454710948),m)
    for k,sgn in [('low',-1),('high',1)]:
        nn=n*(age(z+sgn*float(x['z_error']))-age(z0))/(age(z)-age(z0))
        eq(float(d['seed'])*exp(float(d[k])*nn),m*10**(sgn*float(x['logM_error'])))
t=age(8.129)-age(20)
tr=age(8.129,9.2e-5)-age(20,9.2e-5)
assert 0<t-tr<1.1
print('dt in Myr without and with illustrative radiation',t,tr,'required mean',float(growth[7]['mean'])*t/tr)
print('dawn OK',len(src),len(spec),len(r),len(growth))
