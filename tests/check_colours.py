"""Verify the minimax optima by supporting slopes on all rows, without hulls."""
import csv
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path

ROOT=Path(__file__).resolve().parents[1]


def read(name):
    with (ROOT/'data'/(name+'.csv')).open() as f:
        return list(csv.DictReader(f))


data=read('stokes-flux')
certs=read('colours')
samples={
    'all':data,
    'slit':[r for r in data if r['aperture']=='5' and int(r['cycle'])>2 and F(r['airmass'])<=F(3,2)],
    'march':[r for r in data if r['date'].startswith('2010-03-')]
}
assert list(map(len,samples.values()))==[298,159,13]
assert len(certs)==90
for key,rows in samples.items():
    for triplet in combinations('12345',3):
        group=[c for c in certs if c['sample']==key and c['bands']==''.join(triplet)]
        assert {c['k'] for c in group}==set(triplet)
        assert sum(int(c['chosen']) for c in group)==1
        for c in group:
            i,j,k=c['i'],c['j'],c['k']
            assert {i,j,k}==set(triplet) and int(c['n'])==len(rows)
            u,rho=F(c['weight']),F(c['quotient'])
            assert 0<=u<=1 and rho>=1
            pairs=[]
            for r in rows:
                a,b,d=(F(r['I'+p]) for p in (i,j,k))
                pairs.append(((a+u*(b-a))/d,(b-a)/d))
            lo=min(v for v,_ in pairs)
            hi=max(v for v,_ in pairs)
            assert rho==hi/lo
            assert float(c['u'])==float(u) and float(c['lo'])==float(lo) and float(c['hi'])==float(hi)
            # G=maximum minus rho times minimum is convex, G(u)=0.
            # Supporting affine functions suffice to prove G>=0 on both sides.
            top=[s for v,s in pairs if v==hi]
            base=[s for v,s in pairs if v==lo]
            if u>0:
                assert min(top)-rho*max(base)<=0
            if u<1:
                assert max(top)-rho*min(base)>=0
            err=F(c['radius'])/100
            eps=F(1,10**13)
            def ratio(x):
                return ((1+x)/(1-x))**2
            assert ratio(err-eps)<rho<ratio(err+eps)
            if int(c['chosen']):
                assert rho==min(F(v['quotient']) for v in group)
    worst=max((float(c['radius']),c['bands']) for c in certs
              if c['chosen']=='1' and c['sample']==key)
    print(key,len(rows),'max three-band minimum error in %',worst)
print('All 90 optima verified via supporting lines.')
