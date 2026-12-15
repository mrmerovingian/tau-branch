"""Disjoint triples certify lower bounds on the number of incompatible spectra.
The search is heuristic. Integer inequalities for the saved witnesses are exact.
"""
from fractions import Fraction as Q
from itertools import combinations
import csv
from random import Random
from stokes import read, K, ROOT


def fails(a,b,c,threshold,mode):
    # If all projections on a fixed normal n agree up to r_i, the determinant
    # cannot exceed the largest norm of the signed sum of the opposite sides.
    cross=(b.x-a.x)*(c.y-a.y)-(b.y-a.y)*(c.x-a.x)
    test=(cross*threshold.denominator)**2
    def r(p):
        return threshold.numerator*(K if mode=='uniform' else p.sig)
    l,m,n=r(a),r(b),r(c)
    for i,j in ((1,1),(1,-1),(-1,1),(-1,-1)):
        x=l*(b.x-c.x)+i*m*(c.x-a.x)+j*n*(a.x-b.x)
        y=l*(b.y-c.y)+i*m*(c.y-a.y)+j*n*(a.y-b.y)
        if x*x+y*y>=test:
            return False
    return True


def search(data,w,mode):
    rng=Random(273)
    best=[]
    for _ in range(7):
        group=list(data)
        hit=[]
        for width in [6,10,14,22]:
            rng.shuffle(group)
            used=set()
            for i in range(0,len(group),width):
                for a,b,c in combinations(group[i:i+width],3):
                    if a in used or b in used or c in used:
                        continue
                    if fails(a,b,c,w,mode):
                        hit.append((a.idx,b.idx,c.idx))
                        used.update([a,b,c])
            group=[p for p in group if p not in used]
        if len(hit)>len(best):
            best=hit
    return best


if __name__=='__main__':
    pts=read()
    with (ROOT/'data/stokes-outliers.csv').open('w',newline='') as stream:
        out=csv.writer(stream,lineterminator='\n')
        out.writerow(['mode','tolerance','a','b','c'])
        for mode,levels in [('uniform',['0.0375','0.05','0.1','0.2']),('scaled',['2','3','5','10'])]:
            for k in levels:
                found=search(pts,Q(k),mode)
                print(mode,k,len(found),flush=True)
                for triple in found:
                    out.writerow([mode,k,*triple])
