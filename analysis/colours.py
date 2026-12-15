"""Exact entrywise relative radius to rank two for n positive rows and 3 bands."""
import csv
from fractions import Fraction as Q
from pathlib import Path
from itertools import combinations

ROOT=Path(__file__).resolve().parents[1]


def samples():
    with (ROOT/'data/stokes-flux.csv').open() as f:
        data=list(csv.DictReader(f))
    for name,rows in [('all',data),
                      ('slit',[r for r in data if int(r['cycle'])>=3 and r['aperture']=='5'
                               and Q(r['airmass'])<=Q('1.5')]),
                      ('march',[r for r in data if r['date'].startswith('2010-03-')])]:
        yield name,{int(r['idx']):{b:Q(r['I'+str(b)]) for b in range(1,6)} for r in rows}


def hull(pts):
    def half(rows):
        out=[]
        for c in rows:
            while len(out)>1:
                a,b=out[-2:]
                if (b[0]-a[0])*(c[1]-a[1])>(b[1]-a[1])*(c[0]-a[0]):
                    break
                out.pop()
            out.append(c)
        return out[:-1]
    rows=sorted(set(pts))
    return half(rows)+half(rows[::-1]) if len(rows)>1 else rows


def solve(data,cols,k):
    i,j=[c for c in cols if c!=k]
    p=hull([(row[i]/row[k],row[j]/row[k]) for row in data.values()])
    # u parameterises the convex combination (1-u)*x + u*y before scaling.
    us={Q(0),Q(1)}
    for (x,y),(a,b) in zip(p,p[1:]+p[:1]):
        if x-a!=y-b:
            u=(x-a)/(x-a-y+b)
            if 0<u<1:
                us.add(u)
    def check(u):
        v=[(1-u)*x+u*y for x,y in p]
        lo,hi=min(v),max(v)
        return hi/lo,u,lo,hi
    ratio,u,lo,hi=min(map(check,us))
    return ratio,i,j,k,u,lo,hi


def certificates():
    for key,rows in samples():
        for cols in combinations(range(1,6),3):
            orientations=[solve(rows,cols,k) for k in cols]
            winner=min(orientations)[3]
            for ratio,i,j,k,u,lo,hi in orientations:
                d=float(ratio)**.5
                yield dict(sample=key,n=len(rows),bands=''.join(map(str,cols)),i=i,j=j,k=k,
                           chosen=int(winner==k),radius=100*(d-1)/(d+1),
                           u=float(u),lo=float(lo),hi=float(hi),
                           weight=str(u),quotient=str(ratio))


if __name__=='__main__':
    rows=list(certificates())
    with (ROOT/'data/colours.csv').open('w',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=rows[0],lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)
    print(len(rows),'rational optima for three-band flux matrices')
