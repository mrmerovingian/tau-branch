"""Independent lower certificates, primal witnesses and optional FITS check."""
from collections import defaultdict
from csv import DictReader
from decimal import Decimal as D,getcontext
from itertools import combinations
from pathlib import Path
from statistics import median
import sys

DATA=Path(__file__).resolve().parents[1]/'data'
getcontext().prec=42
T='1716222'
M='25819'


def read(name):
    with (DATA/('peers-'+name+'.csv')).open() as f:
        return list(DictReader(f))


def raw(cache):
    from astropy.io import fits
    records=defaultdict(dict)
    for r in read('forced-sources'):
        records[r['id']][r['k']]=r['ls_id']
    saved=defaultdict(list)
    for r in read('mix-ivar'):
        saved[r['id']].append(r)
    for i,rr in saved.items():
        table={str(o['ls_id_dr11']):o for o in fits.getdata(cache/(i+'.fits'))}
        for r in rr:
            o=table[records[i][r['k']]]
            b=r['band'].lower()
            j=list(o['lc_epoch_index_'+b]).index(int(r['epoch']))
            assert float(o['lc_flux_ivar_'+b][j])==float(r['ivar'])
            assert float(o['lc_flux_'+b][j])==float(r['raw'])


def observations():
    by_id=defaultdict(dict)
    for r in read('mix-ivar'):
        by_id[r['id'],r['band'],r['epoch']][int(r['k'])]=r
    assert read('forced-near')==[{k:v for k,v in r.items() if k!='ivar'} for r in read('mix-ivar')]
    slots=defaultdict(lambda: [[],[]])
    for r in read('forced'):
        if r['use']=='1':
            i,b,e=r['id'],r['band'],r['epoch']
            a=by_id[i,b,e]
            a[0]=r
            slots[i,b,str(int(e)%2)][int(r['late'])].append([
                (D('0.003631')*D(a[j]['raw']),D('0.003631')/D(a[j]['ivar']).sqrt())
                for j in range(len(a))])
    assert len(slots)==164 and sum(len(a)+len(b) for a,b in slots.values())==1760
    return slots


def certificate(terms,d):
    # Any convex combination of the terms is a lower bound on the maximum.
    # Certify via a dual LP with variables u for the mixture and z for min(0,slope).
    from scipy.optimize import linprog
    n=len(terms)
    m=len(terms[0])-1
    obj=[-float(b[0]) for b in terms]+[-float(1-d)]*m
    constraints=[[-float(row[j+1]) for row in terms]+[int(j==k) for k in range(m)] for j in range(m)]
    lp=linprog(obj,A_ub=constraints,b_ub=[0]*m,A_eq=[[1]*n+[0]*m],b_eq=[1],
               bounds=[(0,None)]*n+[(None,0)]*m,options=dict(primal_feasibility_tolerance=1e-10,
                                                              dual_feasibility_tolerance=1e-10))
    w=[max(D(0),D(str(x))) for x in lp.x[:n]]
    assert sum(w)>0
    points=[sum(a*b for a,b in zip(w,col)) for col in zip(*terms)]
    return (points[0]+(1-d)*sum(min(x,0) for x in points[1:]))/sum(w)


def verify(g,delta,error,bound,weights=None):
    cols=[]
    for group,s in zip(g,[1,-1]):
        q=[]
        for row in group:
            z=[x+s*err*error for x,err in row]
            v=[z[0]+sum(max(s*x,0)*s*delta for x in z[1:])]+z[1:]
            q.append(v)
        cols.append(q)
    a,b=cols
    if weights is not None:
        assert len(weights)==len(a[0])-1 and all(0<=v<=1-delta+D('1e-12') for v in weights)
        def avg(r):
            return sum(z*x for z,x in zip(r,[1]+weights))
        gap=min(map(avg,b))-median(map(avg,a))
        assert abs(gap-bound)<D('2e-10'),(bound,gap)
    def over(row):
        return row[0]+sum(max(x,0) for x in row[1:])*(1-delta)
    def under(row):
        return row[0]+sum(min(x,0) for x in row[1:])*(1-delta)
    if min(map(under,b))-median(map(over,a))>=bound:
        return
    for j in b:
        for group in combinations(a,len(a)//2+1):
            combs=combinations(group,1+int(len(a)%2==0))
            terms=[tuple(x-sum(y)/len(y) for x,y in zip(j,zip(*part))) for part in combs]
            if max(map(under,terms))<bound:
                assert certificate(terms,delta)>=bound


def main():
    data=observations()
    out=defaultdict(list)
    rs=read('mix')+read('mix-curves')
    assert len(rs)==1136
    for r in rs:
        key=r['id'],r['band'],r['season']
        d,k=D(r['drift']),D(r['k'])
        v=D(r['lo'])
        assert 0<D(r['hi'])-v<D('1e-9')
        verify(data[key],d,k,v-D('1e-10'),list(map(D,r['weights'].split())))
        if k==0 and d in [0,1]:
            out[r['id'],int(d)].append(v)
    assert {i for (i,d),a in out.items() if d==0 and min(a)>0}=={T,M,'562275'}
    assert {i for (i,d),a in out.items() if d==1 and min(a)>0}=={M,'562275'}
    bounds=read('mix-limits')
    assert len(bounds)==10
    for r in bounds:
        g=data[r['id'],r['band'],r['season']]
        a,b=D(r['lo']),D(r['hi'])
        assert 0<b-a<D('1e-6')
        d,k=(a,D(0)) if r['param']=='drift' else (D(0),a)
        verify(g,d,k,D('1e-13'))
        d,k=(b,D(0)) if r['param']=='drift' else (D(0),b)
        # Independent witness on the other side from the frozen coefficient intervals.
        w=list(map(D,r['witness'].split()))
        verify_value=[]
        for group,s in zip(g,[1,-1]):
            fluxes=[]
            for row in group:
                flux=row[0][0]+s*k*row[0][1]
                for (x,err),z in zip(row[1:],w):
                    y=x+s*k*err
                    assert 0<=z<=1-d
                    flux+=max(z*y*s,(z+d)*y*s)*s
                fluxes.append(flux)
            verify_value.append(fluxes)
        assert min(verify_value[1])<median(verify_value[0])
    print('Checked 41 fields, 1136 extrema, 10 threshold brackets and negative witnesses.')


if __name__=='__main__':
    if len(sys.argv)>1:
        raw(Path(sys.argv[1]))
        print('All neighbour fluxes and variances confirmed from DR11 FITS.')
    else:
        main()
