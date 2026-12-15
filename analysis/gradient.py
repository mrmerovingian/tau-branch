"""Exact bounded-error photometry with an unknown affine drift over each field pair."""
import csv
from collections import defaultdict
from fractions import Fraction as Q
from itertools import combinations
from pathlib import Path

DATA = Path(__file__).resolve().parents[1]/'data'
BUDGETS = (10,15,20,25,30,40,50) # mmag per measured difference
UNIT = 10**8 # input magnitudes
ANGLE = 10**16


def read(name):
    with (DATA/(name+'.csv')).open() as f:
        return list(csv.DictReader(f))


def exact(s,scale):
    u = Q(s)*scale
    assert u.denominator==1,(s,scale)
    return u.numerator


def point(a,b):
    # Catalogue coordinate of the first exposure, no small-angle approximation in the test.
    return (exact(a['ra'],ANGLE),exact(a['dec'],ANGLE),
            exact(b['mag'],UNIT)-exact(a['mag'],UNIT))


def bounds(points):
    def det(i,j,k):
        x,y,_ = points[i]
        X,Y,_ = points[j]
        u,v,_ = points[k]
        return (X-x)*(v-y)-(Y-y)*(u-x)
    ids = range(len(points))
    tri = {k:det(*k) for k in combinations(ids,3)}
    assert all(tri.values())
    tube = []
    radii = [(0,1),(0,1)]
    for i,j,k,l in combinations(ids,4):
        a,b,c,d = tri[j,k,l],-tri[i,k,l],tri[i,j,l],-tri[i,j,k]
        discrepancy = a*points[i][2]+b*points[j][2]+c*points[k][2]+d*points[l][2]
        size = abs(a)+abs(b)+abs(c)+abs(d)
        flag = int(i==0)
        if abs(discrepancy)*radii[flag][1]>size*radii[flag][0]:
            radii[flag] = (abs(discrepancy),size)
        if flag:
            tube.append((discrepancy if a>0 else -discrepancy, size, abs(a)))
    ctrl,qso = (Q(n,d*UNIT) for n,d in radii)
    return ctrl,max(ctrl,qso),tube


def interval(tube,e):
    lower = upper = None
    for x,size,d in tube:
        left = x-e*size
        right = x+e*size
        if lower is None or left*lower[1]>lower[0]*d:
            lower = left,d
        if upper is None or right*upper[1]<upper[0]*d:
            upper = right,d
    return Q(lower[0],lower[1]*UNIT),Q(upper[0],upper[1]*UNIT)


def main():
    sources = read('dense-observed')
    refs = defaultdict(dict)
    for r in read('rapid-controls'):
        refs[r['expid']][r['oid']] = r
    report,proof = [],[]
    for row in read('rapid'):
        a,b = (sources[int(row[h])] for h in ('first','second'))
        left,right = refs[a['expid']],refs[b['expid']]
        pts = [point(a,b)]+[point(left[k],right[k]) for k in sorted(left.keys()&right.keys())]
        ctrl,full,tube = bounds(pts)
        meta = (row['first'],row['second'])
        proof.append((*meta,'radius',ctrl,full))
        for m in BUDGETS:
            if Q(m,1000)<ctrl:
                report.append((*meta,m,float(ctrl),float(full),'infeasible','',''))
                continue
            lo,hi = interval(tube,m*(UNIT//1000))
            assert lo<=hi and (lo<=0<=hi)==(full<=Q(m,1000))
            status = 'compatible' if lo<=0<=hi else 'change'
            report.append((*meta,m,float(ctrl),float(full),status,float(lo),float(hi)))
            proof.append((*meta,m,lo,hi))
    for file,header,data in (
            ('gradient','first second mmag control full status lo hi',report),
            ('gradient-exact','first second level left right',proof)):
        with (DATA/(file+'.csv')).open('w',newline='') as f:
            w = csv.writer(f,lineterminator='\n')
            w.writerow(header.split())
            w.writerows(data)
    print(len(report),len(proof))


if __name__=='__main__':
    main()
