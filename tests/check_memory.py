"""Direct joint likelihood enumeration versus browser bounds and posterior tables."""
import csv
from fractions import Fraction as F
import json
from pathlib import Path
import subprocess
import sys
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'analysis'))
import memory


def direct(k,p,e,n):
    # Each pair is P(observation|B=+), P(observation|B=-).
    outcomes=[(F(1),F(0)),(F(0),F(1))]
    for _ in range(n):
        options=[(1-p,1-p)] if p<1 else []
        for a,b in outcomes:
            options.append((p*((1-e)*a+e*b),p*((1-e)*b+e*a)))
        outcomes=[(1,1)]
        for _ in range(k):
            outcomes=[(a*c,b*d) for a,b in outcomes for c,d in options]
    assert sum(a for a,_ in outcomes)==sum(b for _,b in outcomes)==1
    return sum(abs(a-b) for a,b in outcomes)/2


def check():
    cases=[]
    for k in range(1,5):
        for p in (0,20,50,80,100):
            for e in (0,10,25,40,50):
                cases.append([k,p,e,100])
    js="""const r=require('./assets/reconstruction.js');
    const args=JSON.parse(require('fs').readFileSync(0,'utf8'));
    console.log(JSON.stringify(args.map(([k,p,e,n])=>
      [r.series(k,p/100,e/100,n),r.threshold(k,p,e)])));"""
    rows=json.loads(subprocess.run(['node','-e',js],cwd=ROOT,input=json.dumps(cases),
                     capture_output=True,text=True,check=True).stdout)
    for (k,p,e,n),(series,threshold) in zip(cases,rows,strict=True):
        p,e=F(p,100),F(e,100)
        lam=k*p*(1-2*e)**2
        assert (threshold['bound']>0)==(lam>1 or (lam==1 and k==1))
        assert abs(threshold['lambda']-float(lam))<1e-12
        for point,(lo,hi,one,s) in zip(series,memory.limits(k,float(p),float(e),n),strict=True):
            assert abs(point['lo']-lo)<1e-10 and abs(point['hi']-hi)<1e-11,(k,p,e,point,lo,hi)
            assert abs(point['one']-one)<1e-12 and abs(point['s']-s)<1e-12
        depth={1:3,2:2,3:2,4:1}[k]
        exact=direct(k,p,e,depth)
        law=list(memory.messages(k,p,e,depth))[-1]
        assert exact==sum(abs(x)*v for x,v in law.items())
        assert series[depth]['lo']-1e-13<=exact<=series[depth]['hi']+1e-13
    with (ROOT/'data/memory.csv').open() as stream:
        table=list(csv.DictReader(stream))
    assert len(table)==18
    for row in table:
        k,n=int(row['k']),int(row['n'])
        p,e=F(row['p']),F(row['error'])
        exact=F(row['exact'])
        assert abs(float(exact)-float(row['distance']))<1e-11
        if n<=2 and k<=3:assert direct(k,p,e,n)==exact
    print('100 tree and noise settings, 101 generations, direct likelihoods and 18 exact records agree.')


if __name__=='__main__':check()
