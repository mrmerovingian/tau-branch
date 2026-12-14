"""Check reconstruction against the background, its wave equation and the boundary."""
import csv
import math
import sys
from pathlib import Path

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'analysis'))
import scalar_dec as field


def rows(name):
    with (ROOT/'data'/('dec-'+name+'.csv')).open() as f:
        return [{k:float(v) for k,v in row.items()} for row in csv.DictReader(f)]


data=rows('field')
back=rows('background')
assert len(data)==241
for i,r in enumerate(data):
    a,b=back[i],r['r']
    assert abs(a['r']-b)<1e-10
    k=r['phi_dot']**2/2
    assert k>0 and r['phi_dot']>0 and r['potential']>0
    assert abs(k+r['potential']-a['rho'])<1e-9
    assert abs(k-r['potential']-a['p'])<1e-9
    assert r['barotropic_cs2']<0 and r['canonical_cs2']==1
    if i:assert r['phi']>data[i-1]['phi']
    if i%30==0:
        assert abs(r['phi']-field.sample(r['eta'],1536)['phi'])<1e-9
    if i in (0,240):
        continue
    # Central finite differences for the Klein-Gordon equation in proper time.
    u,v=data[i-1],data[i+1]
    dt=(v['eta']-u['eta'])*b
    dV=(v['potential']-u['potential'])/(v['phi']-u['phi'])
    dd=(v['phi_dot']-u['phi_dot'])/dt
    hubble=(v['r']-u['r'])/dt/b
    assert abs(dd+3*hubble*r['phi_dot']+dV)<.002
b=data[120]['r']
assert -9.16<data[120]['barotropic_cs2']<-9.15
m2=2*(data[121]['potential']-data[120]['potential'])/data[121]['phi']**2
assert abs(m2-(4*field.Q-9*b)*(field.Q-b)/(b**4*(6*b-4*field.Q)))<.04
print('Scalar field controls passed: 241 states. Potential curvature from differences',m2)
