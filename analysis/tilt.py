"""Search for three-epoch contradictions surviving an arbitrary colour slope.
The search is exploratory. tests/check_tilt.py verifies each selected witness.
"""
import csv
from itertools import combinations
from math import log,log1p,tanh,floor
from pathlib import Path

ROOT=Path(__file__).resolve().parents[1]
if __package__:
    from .continuum import CASES,windows
    from .colours import samples
else:
    from continuum import CASES,windows
    from colours import samples

PROJECTIONS=list(combinations(range(5),3))
DRIFTS=(-1,0,2,5,10,20)  # -1 exact band model, others continuous model, per 2000 A


def data_sets():
    flux={m:{} for m in CASES}
    with (ROOT/'data/continuum.csv').open() as f:
        for r in csv.DictReader(f):
            flux[r['mask']][int(r['idx'])]=[log(float(r['I'+str(j)])) for j in range(1,6)]
    for mask,table in flux.items():
        windows_b=windows(*CASES[mask])
        centre=[(w[0][0]+w[-1][1])/2 for w in windows_b]
        width=[(w[-1][1]-w[0][0])/2 for w in windows_b]
        w=[(centre[k]-centre[j])/(centre[k]-centre[i]) for i,j,k in PROJECTIONS]
        radii=[q*width[i]+width[j]+(1-q)*width[k] for (i,j,k),q in zip(PROJECTIONS,w)]
        curve={idx:[q*v[i]+(1-q)*v[k]-v[j] for (i,j,k),q in zip(PROJECTIONS,w)]
               for idx,v in table.items()}
        for name,rows in samples():
            yield name,mask,{idx:curve[idx] for idx in rows},radii


def best(curves,active,penalty):
    # Candidate triples of low projections. A sufficient certificate, not an optimum.
    ids=sorted({i for p in range(10) for i in
                sorted(active,key=lambda idx:curves[idx][p])[:5]})
    # Any of the three epochs might be the one in the middle.
    gaps={(i,j):[curves[j][p]-curves[i][p]-penalty[p] for p in range(10)]
          for i in ids for j in ids if i!=j}
    winner=0
    chosen=None
    for i,j,k in combinations(ids,3):
        options=[]
        for r,p,q in [(i,j,k),(j,k,i),(k,i,j)]:
            a,b=gaps[r,p],gaps[r,q]
            maximum=max(map(min,a,b))
            if maximum<=winner:
                break
            options.append(maximum)
        else:
            winner,chosen=min(options),(i,j,k)
    if not chosen:
        return None
    i,j,k=chosen
    rows=[]
    for r,p,q in [(i,j,k),(j,k,i),(k,i,j)]:
        m,h=max((min(a,b),z) for z,(a,b) in enumerate(zip(gaps[r,p],gaps[r,q])))
        rows.append((r,p,q,''.join(str(n+1) for n in PROJECTIONS[h]),m))
    return rows


def refine(curves,penalty,seed):
    # For every possible middle epoch i, mark potential endpoints j that
    # would contradict it at the seed level in some projection. Intersect
    # the sets to retain only triples with three such contradictions.
    ids=sorted(curves)
    winner=min(t[-1] for t in seed) if seed else 0.
    floor_g=winner-1e-12
    flags={i:1<<i for i in ids}
    larger={}
    for i in ids:
        row=[0]*10
        limits=[x+y+floor_g for x,y in zip(curves[i],penalty)]
        for j in ids:
            if j!=i:
                for p,(score,limit) in enumerate(zip(curves[j],limits)):
                    if score>limit:
                        row[p]|=flags[j]
        larger[i]=row
    def ends(i,j):
        partners=0
        for m in larger[i]:
            if m&flags[j]:
                partners|=m
        return partners
    def point(i,j,k):
        d,p=max((min(y,z)-x-t,h) for h,(x,y,z,t) in enumerate(
            zip(curves[i],curves[j],curves[k],penalty)))
        return (i,j,k,''.join(str(a+1) for a in PROJECTIONS[p]),d)
    for i,j in combinations(ids,2):
        ks=ends(i,j)&ends(j,i)&(-1<<(j+1))
        while ks:
            low=ks&-ks
            ks-=low
            k=low.bit_length()-1
            if not ends(k,i)&flags[j]:
                continue
            rows=[point(i,j,k),point(j,k,i),point(k,i,j)]
            margin=min(r[-1] for r in rows)
            if margin>winner:
                winner,seed=margin,rows
    return seed


def search(sample,mask,curve,radii):
    for drift in DRIFTS:
        if drift==-1:
            continue
        slope=log1p(max(drift,0)/100)/2000
        penalty=[2*slope*width for width in radii]
        pool=set(curve)
        for number in range(1,5):
            selected=best(curve,pool,penalty)
            if number==1:
                selected=refine(curve,penalty,selected)
            if not selected:
                break
            radius=min(tanh(r[-1]/4)*100 for r in selected)
            lower=floor(radius*1e6)/1e6
            if lower<=0:
                break
            for r,p,q,bands,gap in selected:
                pool.remove(r)
                for value in ([-1,0] if drift==0 else [drift]):
                    yield dict(mask=mask,sample=sample,drift=value,group=number,
                               idx=r,first=p,last=q,bands=bands,lower=lower,gap=gap)


if __name__=='__main__':
    rows=[r for data in data_sets() for r in search(*data)]
    with (ROOT/'data/tilt.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=rows[0],lineterminator='\n')
        w.writeheader()
        w.writerows(rows)
    print(len(rows)//3,'triples')
