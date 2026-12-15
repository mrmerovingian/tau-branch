"""Deterministic upper bound on a coherent two-level modulation of 3C 273."""
import csv
import heapq
from fractions import Fraction as F
from itertools import combinations
from collections import defaultdict
if __package__:
    from .palette import DATA, nights, inputs, colour
else:
    from palette import DATA, nights, inputs, colour

TICK = 10**9
PERIODS = (60,75,90,120,180,240,300,450,600,900,1200,1800,2700,3600,5400,7200,10800,14400,21600,43200,86400)


def pairs():
    colours,coeff = inputs()
    with (DATA/'dense-observed.csv').open() as f:
        qso = {r['expid']:r['oid'] for r in csv.DictReader(f)}
    for (day,band,sample),frames in nights():
        if sample!='all':
            continue
        h = F(16 if band=='g' else 29,1000)
        xy,mag = {},{}
        for e,frame in frames.items():
            for oid,r in frame.items():
                xy.setdefault(oid,(F(r['ra']),F(r['dec'])))
                mag[e,oid] = F(r['mag'])+coeff[e]*colour(colours[day,band,oid],'ps1')
        # Translating and scaling axes leaves the barycentric weights invariant.
        q = qso[e]
        assert all(qso[i]==q for i in frames)
        cross = {(i,j):(x-xy[q][0])*(v-xy[q][1])-(y-xy[q][1])*(u-xy[q][0])
                 for i,(x,y) in xy.items() for j,(u,v) in xy.items()}
        plans = {}
        for i,j,k in combinations(sorted(set(xy)-{q}),3):
            a,b,c = cross[j,k],cross[k,i],cross[i,j]
            z = a+b+c
            if z:
                plans[i,j,k] = a/z,b/z,c/z,1+(abs(a)+abs(b)+abs(c))/abs(z)
        for e,f in combinations(frames,2):
            d = {i:mag[f,i]-mag[e,i] for i in frames[e].keys() & frames[f].keys()}
            error = 2*h+abs(coeff[f]-coeff[e])/10
            plus = minus = None
            for ids in combinations(sorted(set(d)-{q}),3):
                if ids not in plans:
                    continue
                i,j,k = ids
                a,b,c,total = plans[ids]
                residual = d[q]-a*d[i]-b*d[j]-c*d[k]
                width = total*error
                if plus is None or plus>width+residual:
                    plus = width+residual
                if minus is None or minus>width-residual:
                    minus = width-residual
            assert plus>0 and minus>0
            yield e,f,band,plus,minus


def times():
    out = {}
    with (DATA/'dense-observed.csv').open() as f:
        for r in csv.DictReader(f):
            t = (F(r['hjd'])-2458000)*86400*TICK
            assert t.denominator==1 and F(r['exptime'])==30
            out[r['expid']] = int(t)
    return out


def bound(rows,clock,p,jitter):
    cycle,guard = p*TICK,(15+jitter)*TICK
    changes = defaultdict(list)
    changes[0],changes[cycle] = [],[]
    for i,(e,f,_,plus,minus) in enumerate(rows):
        a,b = clock[e]%cycle,clock[f]%cycle
        ends = sorted({0,cycle}|{(t+u+v)%cycle for t in (a,b)
                                 for u in (-guard,guard) for v in (0,cycle//2)})
        for left,right in zip(ends,ends[1:]):
            # Double all times for exact midpoints.
            first = (2*a-left-right)%(2*cycle)
            last = (2*b-left-right)%(2*cycle)
            x,y = first%cycle,last%cycle
            valid = (2*guard<x<cycle-2*guard and 2*guard<y<cycle-2*guard
                     and first//cycle!=last//cycle)
            changes[left].append((i,(plus if first<cycle else minus) if valid else None))
    edges = sorted(changes)
    active = {}
    heap = []
    empty,minimum = 0,len(rows)
    worst = F(0)
    phase = None
    for left,right in zip(edges,edges[1:]):
        for i,u in changes[left]:
            if u is None:
                active.pop(i,None)
            else:
                active[i] = u
                heapq.heappush(heap,(u,i))
        minimum = min(minimum,len(active))
        while heap and active.get(heap[0][1])!=heap[0][0]:
            heapq.heappop(heap)
        if not heap:
            empty += 1
            if empty==1:
                phase = (left+right)/(2*TICK)
        elif not empty and heap[0][0]>worst:
            worst = heap[0][0]
            phase = (left+right)/(2*TICK)
    n = -((-worst.numerator*10**8)//worst.denominator)
    upper = '' if empty else f'{n//10**8}.{n%10**8:08d}'
    return p,jitter,len(edges)-1,empty,minimum,upper,phase


def write(name,columns,rows):
    with (DATA/(name+'.csv')).open('w',newline='') as f:
        w = csv.writer(f,lineterminator='\n')
        w.writerow(columns.split())
        w.writerows(rows)


if __name__=='__main__':
    rows = list(pairs())
    assert len(rows)==632
    write('beacon-pairs','first second band plus minus',rows)
    clock = times()
    results = [bound(rows,clock,p,j) for j in (0,1,5) for p in PERIODS]
    write('beacon','period jitter cells empty minpairs upper phase',results)
    print(len(rows),'pairs,',len(results),'settings,',sum(r[2] for r in results),'open cells')
