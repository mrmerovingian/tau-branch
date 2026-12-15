"""Test table independently by interval endpoints and extremal two-point echoes."""
from csv import DictReader
from fractions import Fraction as F
from pathlib import Path

data=Path(__file__).resolve().parents[1]/'data'
methods=['raw','adc','jav']
catalog={}
with (data/'echo-sample-lag.csv').open() as f:
    for row in DictReader(f):
        if all(row[k] for k in methods):
            catalog.setdefault(row['id'],{})[row['band']]=[
                tuple(int(row[k+j]) for j in ('','_minus','_plus')) for k in methods]

with (data/'echo-contrast.csv').open() as f:
    rows=list(DictReader(f))
assert {r['id'] for r in rows}=={k for k,d in catalog.items() if len(d)==2}
assert len(rows)==373
for r in rows:
    d=catalog[r['id']]
    a,b=d['W1'],d['W2']
    left=lambda seq,k:min(y-k*low for y,low,_ in seq)
    right=lambda seq,k:max(y+k*up for y,_,up in seq)
    crit=F(int(r['num']),int(r['den']))
    assert left(b,crit)==right(a,crit)
    x=right(a,1)
    y=left(b,1)
    assert int(r['upper1'])==x and int(r['lower2'])==y
    assert int(r['reverse'])==left(a,1)-right(b,1)
    assert int(r['matched'])==min(left([v],1)-right([w],1) for v,w in zip(b,a))
    assert int(r['gap'])==y-x
    if y>x:
        for scale in (F(5,4),2,4,10):
            B=scale*y
            p,q=F(x,B),F(y,B)
            k=F(y*(B-x),x*(B-y))
            assert k*p/(1-p+k*p)==q and B*(q-p)==y-x
assert sum(int(r['matched'])>0 for r in rows)==12
assert sum(int(r['reverse'])>0 for r in rows)==0
assert {r['id'] for r in rows if int(r['gap'])>0}=={'36047','1413956','1561676','1666630','1716222','2578827'}
assert all(int(r['num'])<2*int(r['den']) for r in rows)
print('373 envelopes, all breakpoints and 24 sharp two-point solutions verified')
