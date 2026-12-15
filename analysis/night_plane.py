"""One affine correction per exposure. Small dual simplex, exact rational witnesses."""
import csv
from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path

DATA = Path(__file__).resolve().parents[1]/'data'


def nights():
    controls = defaultdict(dict)
    with (DATA/'rapid-controls.csv').open() as f:
        for r in csv.DictReader(f):
            controls[r['expid']][r['oid']] = r
    groups = defaultdict(list)
    with (DATA/'dense-observed.csv').open() as f:
        for r in csv.DictReader(f):
            if r['expid'] in controls:
                groups[int(F(r['mjd'])),r['band']].append(r)
    for (day,band),targets in sorted(groups.items()):
        for sample in ('controls','all'):
            frames = {}
            for r in sorted(targets,key=lambda a:F(a['mjd'])):
                src = controls[r['expid']].copy()
                if sample=='all':
                    src[r['oid']] = r
                frames[r['expid']] = src
            yield (day,band,sample),frames


def design(frames):
    # First measured coordinates of each object within one UTC day and filter.
    coords = {}
    entries = []
    for e,frame in frames.items():
        for oid,r in sorted(frame.items()):
            coords.setdefault(oid,(F(1),60*(F(r['ra'])-187),60*(F(r['dec'])-2)))
            entries.append((e,oid,F(r['mag'])))
    common = sorted(set.intersection(*(set(f) for f in frames.values())))
    def area(ids):
        (_,x,y),(_,a,b),(_,u,v) = [coords[i] for i in ids]
        return abs((a-x)*(v-y)-(u-x)*(b-y))
    anchors = max(combinations(common,3),key=area)
    ids = {oid:i for i,oid in enumerate(coords)}
    slopes = {e:len(ids)+3*j for j,e in enumerate(list(frames)[1:])}
    vec,obs,base,used = [],[],[],set()
    for j,(e,oid,y) in enumerate(entries):
        row = {ids[oid]:F(1)}
        if e in slopes:
            row.update({slopes[e]+k:v for k,v in enumerate(coords[oid])})
        if oid not in used or (e in slopes and oid in anchors):
            base.append(j)
            used.add(oid)
        vec.append(row)
        obs.append(y)
    assert len(base)==len(ids)+3*len(slopes)
    return entries,vec,obs,base,ids,slopes


def solve(A,R):
    """Gauss-Jordan with one or more right hand sides."""
    n = len(A)
    tab = [list(a)+list(r) for a,r in zip(A,R)]
    for j in range(n):
        k = max(range(j,n),key=lambda i:abs(tab[i][j]))
        tab[j],tab[k] = tab[k],tab[j]
        d = tab[j][j]
        assert d
        tab[j] = [x/d for x in tab[j]]
        for i in range(n):
            if i!=j and tab[i][j]:
                a = tab[i][j]
                tab[i] = [x-a*y for x,y in zip(tab[i],tab[j])]
    return [r[n:] for r in tab]


def fit(rows,obs,base,*,return_basis=False):
    # max y^T w, M^T w=0, ||w||_1<=1. Two nonnegative columns per signed weight.
    n = len(base)+1
    def matrix(active):
        return [[s*rows[i].get(j,F(0)) for j in range(n-1)]+[F(1)] for i,s in active]
    active = [(i,1) for i in base]+[(base[0],-1)]
    a = [list(map(float,r)) for r in zip(*matrix(active))]
    inv = solve(a,[[float(i==j) for j in range(n)] for i in range(n)])
    X = [{k:float(x) for k,x in r.items()} for r in rows]
    Y = list(map(float,obs))
    for _ in range(1000):
        costs = [Y[i]*s for i,s in active]
        p = [sum(x*y for x,y in zip(costs,col)) for col in zip(*inv)]
        err = [y-sum(p[k]*x for k,x in r.items()) for y,r in zip(Y,X)]
        enter = max(range(len(err)),key=lambda i:abs(err[i]))
        if abs(err[enter])<=p[-1]+1e-9:
            break
        s = 1 if err[enter]>0 else -1
        direction = [r[-1]+s*sum(r[k]*x for k,x in X[enter].items()) for r in inv]
        leave = min((j for j,x in enumerate(direction) if x>1e-9),
                    key=lambda j:(max(0.,inv[j][-1])/direction[j],j))
        active[leave] = enter,s
        pivot = [v/direction[leave] for v in inv[leave]]
        inv = [pivot if j==leave else [x-direction[j]*y for x,y in zip(r,pivot)]
               for j,r in enumerate(inv)]
    else:
        raise RuntimeError('Iteration limit')
    A = matrix(active)
    p = [r[0] for r in solve(A,[[s*obs[i]] for i,s in active])]
    dual = solve(list(zip(*A)),[[F(j==n-1)] for j in range(n)])
    assert min(r[0] for r in dual)>=0
    weights = {i:s*w for (i,s),(w,) in zip(active,dual) if w}
    assert max(abs(y-sum(p[k]*x for k,x in r.items())) for y,r in zip(obs,rows))==p[-1]
    assert sum(obs[i]*v for i,v in weights.items())==p[-1]
    if return_basis:
        return p,weights,active
    return p,weights


def main():
    cert,results = [],[]
    for key,frames in nights():
        entries,vec,obs,base,ids,slopes = design(frames)
        for unit in ('mag','catalogue'):
            tag = (*key,unit)
            scale = [F(1) if unit=='mag' else F(frames[e][o]['magerr']) for e,o,_ in entries]
            scaled = [{j:v/z for j,v in row.items()} for z,row in zip(scale,vec)]
            p,w = fit(scaled,[y/z for y,z in zip(obs,scale)],base)
            w = {i:v/scale[i] for i,v in w.items()}
            results.append((*tag,len(frames),len(ids),len(entries),float(p[-1]),p[-1]))
            for oid,j in ids.items():
                cert.append((*tag,'star',oid,'',p[j]))
            for e,j in slopes.items():
                for k,name in enumerate(('offset','ra','dec')):
                    cert.append((*tag,name,e,'',p[j+k]))
            for i,weight in w.items():
                cert.append((*tag,'weight',*entries[i][:2],weight))
    for name,fields,records in (
        ('night-plane','mjd band sample unit frames sources readings radius exact',results),
        ('night-proof','mjd band sample unit type key oid value',cert)):
        with (DATA/(name+'.csv')).open('w',newline='') as f:
            writer = csv.writer(f,lineterminator='\n')
            writer.writerow(fields.split())
            writer.writerows(records)
    print(len(results),len(cert),max(results,key=lambda r:r[-1]))


if __name__=='__main__':
    main()
