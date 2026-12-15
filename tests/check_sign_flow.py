"""Consistency tests for both CSV tables. Mesh defects are not error bounds."""
import csv
from fractions import Fraction as F
import json
import math
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
def read(name):
    with (ROOT / 'data' / (name+'.csv')).open() as file:
        table = {}
        for row in csv.DictReader(file):
            d = row.pop('direction')
            profile = row.pop('profile','single')
            v = {k:float(x) for k,x in row.items()}
            key = (d, v['A'], profile, v['label'], int(v['N']))
            assert key not in table and all(map(math.isfinite, v.values()))
            table[key] = v
    return table


def audit(table, pair):
    assert len(table) == (328 if pair else 56)
    for (d,a,p,s,n), v in table.items():
        assert d in ('in','out') and n in (256,512,1024,2048)
        assert v['q'] == (0 if d=='out' else 1.02)
        assert v['iteration_max'] < 2e-12
        assert abs(v['M_far']-3/7-(6.75116813010*a*a if d=='out' else 0))<2e-10
        sign = -1 if d=='out' else 1
        assert v['qL']*sign>0 and v['qR']*sign>0
        if d=='in':
            q=v['q']
            # X=-r |grad r|^2, Z=X-r^3 phi^2/21
            z=-v['w']+1/(7*q**3)-1/q+(a*v['psi_over_A'])**2/(42*q)
            assert z>1/256
        if not pair:
            assert 0.9<v['psi_over_A']<1.2
            if not a:
                assert 94/103<v['psi_over_A']<112/103
                assert abs(v['w']+6/7)<1e-14
            if n>=512:
                prev=table[d,a,p,s,n//2]
                assert v['E_max']<prev['E_max']*.24
                assert v['alternate_max']<prev['alternate_max']*.25
        if n==2048:
            assert v['E_max']<1.5e-7 and v['alternate_max']<4.1e-5
            prev=table[d,a,p,s,1024]
            for field,tol in [('V',3e-8),('psi_over_A',2.7e-4 if pair else 1.4e-6),
                              ('w',3e-6),('qL',5e-6),('qR',1e-6)]:
                assert abs(v[field]-prev[field])<tol, (d,a,p,s,field)
    print(len(table), 'runs, mass, null signs, trap barrier and mesh checks passed')


def check():
    c = F(1,8)*F(3,7)
    assert (F(33,32)**2-1)<F(1,4) and 2*c/(1-c)==F(6,53)<F(1,5)
    assert F(4)*F(5,4)==5 and 5**2*2==50
    single, pairs = read('sign-flow'), read('sign-profiles')
    audit(single,False)
    audit(pairs,True)
    for d in ('in','out'):
        for n in (1024,2048):
            sep=[]
            for j in range(-20,21):
                r,t=(pairs[d,.04,p,j/160,n] for p in ('same','flip'))
                y,z = r['psi_over_A'],t['psi_over_A']
                if j<=-16:
                    assert abs(y)+abs(z)<1e-10
                if j<=0:
                    assert abs(y-(1 if d=='in' else -1)*z)<1e-12
                    for name in ('V','w','qL','qR'):
                        assert abs(r[name]-t[name])<1e-12
                if j==0:
                    assert .45<y<.55
                sep.append(abs(y-z))
            print(d,n,'sampled maximum difference/A',max(sep))
            assert 1.04<max(sep)<1.06
    # The site displays the rounded sampled data, also when run via file://.
    src=(ROOT/'assets/sign-samples.js').read_text()
    view=json.loads(src.split('window.signSamples=')[1].rstrip(';\n'))
    for a,inside,outside in view['single']:
        for d,y in (('in',inside),('out',outside)):
            assert abs(single[d,a,'single',3/16,2048]['psi_over_A']-y)<1e-8
    for d in ('in','out'):
        assert len(view[d])==41
        for j,(same,flip) in enumerate(view[d],-20):
            for p,y in [('same',same),('flip',flip)]:
                assert abs(pairs[d,.04,p,j/160,2048]['psi_over_A']-y)<1e-8
    assert len(view['single'])==7
    print('Web samples match both full-precision CSV tables.')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run without -O.')
    check()
