"""Upper limits for an ideal 30-second integration at any initial phase.
The subdivision is a search. Only its final interval cover is used for proof.
"""
import csv
from fractions import Fraction as F
from math import factorial
from heapq import heappush,heappop
if __package__:
    from .beacon import TICK, DATA, PERIODS, times, write
else:
    from beacon import TICK, DATA, PERIODS, times, write

UNIT = 10**10
SCALE = 10000
INF = 10**18
D = TICK*2**25


def ratios():
    # exp(5/2 * a)>10 by a positive partial sum, hence a>0.4 ln(10).
    a = F(921034038,10**9)
    assert sum((5*a/2)**i/factorial(i) for i in range(24))>10
    with (DATA/'beacon-pairs.csv').open() as f:
        for row in csv.DictReader(f):
            i,j = row['first'],row['second']
            values = []
            for k in ('plus','minus'):
                x = F(row[k])*a
                assert 0<x<1
                y = F(2)
                for n in range(13,0,-1):
                    y = 1+x*y/n
                values.append(-((-y.numerator*UNIT)//y.denominator))
            yield i,j,*values


def coverage(p,jitter,items,ts):
    # Lattice units of D ticks/s. Phase intervals are closed, without gaps.
    cycle,guard = p*D,jitter*D
    ids = sorted({i for a,b,_,_ in items for i in (a,b)})
    index = {i:k for k,i in enumerate(ids)}
    peaks = [(ts[i]*(D//TICK)-cycle//4)%cycle for i in ids]
    bounds = [(index[a],index[b],x,y) for a,b,x,y in items]
    edge,full = cycle//4+15*D,30*D

    def inspect(start,end):
        mid = (start+end)//2
        assert mid*2==start+end
        rad = (end-start)//2+guard
        lo,hi = [],[]
        for peak in peaks:
            dist = abs(peak-mid)
            if 2*dist>cycle:
                dist = cycle-dist
            z = edge-dist
            lo.append(min(full,max(0,z-rad)))
            hi.append(min(full,max(0,z+rad)))
        best,witness = INF,0
        for n,(i,j,plus,minus) in enumerate(bounds,1):
            if lo[i]>hi[j]:
                den = UNIT*lo[i]-plus*hi[j]
                k = plus
                which = n
            elif lo[j]>hi[i]:
                den = UNIT*lo[j]-minus*hi[i]
                k = minus
                which = -n
            else:
                continue
            if den>0:
                u = ((k-UNIT)*full*SCALE+den-1)//den
                if u<best:
                    best,witness = u,which
        return best,witness

    heap = []
    def add(left,right):
        best,witness = inspect(left,right)
        heappush(heap,(-best,left,right,witness))
    add(0,cycle)
    floor = 0
    while -heap[0][0]>floor+1:
        neg,left,right,idx = heappop(heap)
        mid = (left+right)//2
        floor = max(floor,inspect(mid,mid)[0])
        if floor==INF:
            return (p,jitter,'',0,mid),[]
        if -neg<=floor+1 or right-left<=cycle//(2**24):
            heappush(heap,(neg,left,right,idx))
            break
        add(left,mid)
        add(mid,right)
    assert -heap[0][0]<INF
    return (p,jitter,-heap[0][0],len(heap),''),[
        (p,jitter,left,right,i,-neg) for neg,left,right,i in sorted(heap,key=lambda x:x[1])]


if __name__=='__main__':
    ts = times()
    items = list(ratios())
    limits,certificate = [],[]
    for j in (0,1,5):
        for p in PERIODS:
            result,rows = coverage(p,j,items,ts)
            limits.append(result)
            certificate.extend(rows)
    write('integrated','period jitter bp intervals gap_tick',limits)
    write('integrated-cover','period jitter left right pair bp',certificate)
    print(len(limits),'limits and',len(certificate),'closed intervals')
