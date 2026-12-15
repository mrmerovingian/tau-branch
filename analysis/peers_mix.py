"""Worst late point minus early median over time-varying DR11 component weights."""
from collections import defaultdict
from csv import DictWriter, DictReader
from decimal import Decimal as D, getcontext
from hashlib import sha256
from itertools import combinations
from pathlib import Path
from statistics import median
import sys

getcontext().prec=48
DATA=Path(__file__).resolve().parents[1]/'data'
T='1716222'
M='25819'
U=D('0.003631')
Z=D(0)


def read(name):
    with (DATA/(name+'.csv')).open() as f:
        return list(DictReader(f))


def save(name,rows):
    with (DATA/(name+'.csv')).open('w',newline='') as f:
        w=DictWriter(f,list(rows[0]),lineterminator='\n')
        w.writeheader()
        w.writerows(rows)


def extract(cache):
    from astropy.io import fits
    comps=defaultdict(dict)
    for r in read('peers-forced-sources'):
        comps[r['id']][int(r['k'])]=r
    tables={}
    for i,rows in comps.items():
        path=cache/(i+'.fits')
        assert sha256(path.read_bytes()).hexdigest()==rows[0]['sha256']
        objects={str(o['ls_id_dr11']):o for o in fits.getdata(path) if o['brick_primary']}
        for k,r in rows.items():
            tables[i,k]=objects[r['ls_id']]
    out=[]
    for r in read('peers-forced-near'):
        o=tables[r['id'],int(r['k'])]
        b=r['band'].lower()
        j,=[j for j,x in enumerate(o['lc_epoch_index_'+b]) if x==int(r['epoch'])]
        assert float(o['lc_flux_'+b][j])==float(r['raw'])
        ivar=float(o['lc_flux_ivar_'+b][j])
        assert ivar>0
        out.append(dict(**r,ivar=ivar))
    save('peers-mix-ivar',out)


def groups():
    near=defaultdict(list)
    for r in read('peers-mix-ivar'):
        group=near[r['id'],r['band'],r['epoch']]
        assert int(r['k'])==len(group)+1
        group.append(r)
    data=defaultdict(lambda:[[],[]])
    for r in read('peers-forced'):
        if int(r['use']):
            i,b,e=r['id'],r['band'],r['epoch']
            comps=[r]+near[i,b,e]
            values=[(D(c['raw'])*U,U/D(c['ivar']).sqrt()) for c in comps]
            data[i,b,int(e)%2][int(r['late'])].append(values)
    return data


def adjust(g,drift,k):
    # Low late and high early. Every component may have its own drift interval.
    for rows,sign in zip(g,(1,-1)):
        adjusted=[]
        for r in rows:
            a=[y+sign*k*err for y,err in r]
            base=a[0]+drift*sum(x for x in a[1:] if x*sign>0)
            adjusted.append((base,*[(1-drift)*x for x in a[1:]]))
        yield adjusted


def evaluate(a,x):
    return a[0]+sum(v*w for v,w in zip(a[1:],x))


def terms(early,late):
    # Median of even n is the maximum over subsets of size n/2+1
    # of the minimum over distinct pair averages within the subset.
    size=len(early)//2+1
    values=[tuple(a-b for a,b in zip(late,e)) for e in early]
    for sub in combinations(values,size):
        if len(early)%2:
            yield sub
        else:
            yield [tuple((i+j)/2 for i,j in zip(a,b)) for a,b in combinations(sub,2)]


def lower(a):
    return a[0]+sum(y for y in a[1:] if y<0)


def solve(g,drift=Z,k=Z):
    early,late=adjust(g,drift,k)
    dim=len(early[0])-1
    def obj(x):
        return min(evaluate(a,x) for a in late)-median(evaluate(a,x) for a in early)
    zero=(Z,)*dim
    up=obj(zero)
    x=zero
    if not dim or drift==1:
        return up,up,x
    lo=up
    for j in late:
        for matrix in terms(early,j):
            if max(map(lower,matrix))>=up:
                continue
            from scipy.optimize import linprog
            r=linprog([0]*dim+[1],A_ub=[list(a[1:])+[-1] for a in matrix],
                      b_ub=[-a[0] for a in matrix],bounds=[(0,1)]*dim+[(None,None)],
                      options=dict(primal_feasibility_tolerance=1e-10,dual_feasibility_tolerance=1e-10))
            assert r.success
            # Evaluate both sides without trusting the LP status or tolerances.
            u=tuple(max(Z,min(D(1),D(str(t)))) for t in r.x[:-1])
            val=obj(u)
            if val<up:
                x,up=u,val
            y=[max(Z,-D(str(t))) for t in r.ineqlin.marginals]
            assert sum(y)>0
            avg=[sum(z*t for z,t in zip(col,y))/sum(y) for col in zip(*matrix)]
            lo=min(lo,lower(avg))
    lo=min(lo,up)
    assert up-lo<D('1e-9'),(lo,up)
    return lo,up,x


def result(key,g,d,k):
    lo,up,x=solve(g,d,k)
    return dict(id=key[0],band=key[1],season=key[2],early=len(g[0]),late=len(g[1]),
                drift=d,k=k,lo=f'{lo-D("1e-13"):.14f}',hi=f'{up+D("1e-13"):.14f}',
                weights=' '.join(f'{(1-d)*z:.13f}' for z in x))


def main():
    data=groups()
    fixed=[result(key,g,d,Z) for key,g in data.items() for d in [Z,D(1)]]
    save('peers-mix',fixed)
    print([(r['id'],r['band'],r['season'],r['drift'],r['lo']) for r in fixed if r['id'] in (T,M)],flush=True)
    special=[(key,g) for key,g in data.items() if key[0] in (T,M)]
    curves=[result(key,g,d,k) for key,g in special
            for d,k in ([(D(j)/40,Z) for j in range(41)]+[(Z,D(j)/20) for j in range(1,61)])]
    save('peers-mix-curves',curves)
    thresholds=[]
    for key,g in special:
        for param in ['drift','error']:
            def limits(a):
                return solve(g,a,Z) if param=='drift' else solve(g,Z,a)
            left,right=Z,D(1 if param=='drift' else 8)
            if limits(right)[0]>0:
                continue
            assert limits(left)[0]>0
            while right-left>D('1e-6'):
                mid=(left+right)/2
                low,high,_=limits(mid)
                if low>D('1e-12'):
                    left=mid
                else:
                    assert high<D('-1e-12')
                    right=mid
            w=limits(right)[2]
            factor=1-right if param=='drift' else 1
            thresholds.append(dict(id=key[0],band=key[1],season=key[2],param=param,
                                   lo=left,hi=right,witness=' '.join(str(z*factor) for z in w)))
    save('peers-mix-limits',thresholds)


if __name__=='__main__':
    if len(sys.argv)>1:
        extract(Path(sys.argv[1]))
    else:
        main()
