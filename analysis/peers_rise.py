"""Paired median rises and partial identification with unmeasured visits."""
from collections import defaultdict
from math import inf, isfinite
from statistics import median
from peers_predict import load,save

MODES=('primary','strict','abc','partial')


def median_range(vals,n):
    m=n-len(vals)
    assert m>=0 and all(x>0 for x in vals)
    if not n:
        return 0.,inf
    return median(vals+[0.]*m),median(vals+[inf]*m)


def bounds(early,late,n0,n1):
    limits=[]
    for b in (0,1):
        a,c=median_range([u[b] for u in early],n0)
        d,f=median_range([u[b] for u in late],n1)
        limits.append((d/c-1,f/a-1 if a>0 else inf))
    return min(x[0] for x in limits),min(x[1] for x in limits)


def collect(group,visits,epochs,case):
    table=defaultdict(dict)
    for r in epochs:
        table[(r['id'],r['epoch'])][r['band']]=float(r['flux'])
    counts=defaultdict(lambda:[0,0])
    fluxes=defaultdict(lambda:[[],[]])
    for r in visits:
        i,j=r['id'],int(r['late'])
        cross=int(r['cross'])
        if cross and case!='partial':
            continue
        counts[i][j]+=1
        if case=='abc' or cross:
            name='abc' if case=='abc' else 'early'
            if not r['mjd_'+name]:
                continue
            pair=tuple(float(r[q+'_'+name]) for q in ('w1','w2'))
        elif int(r['valid']):
            v=table[i,r['epoch']]
            pair=(v['W1'],v['W2'])
        else:
            continue
        fluxes[i][j].append(pair)
    rows=[]
    a,b=(12,8) if case=='strict' else (8,5)
    for obj in group:
        i=obj['id']
        e,l=fluxes[i]
        n0,n1=counts[i]
        lo,hi=bounds(e,l,n0,n1)
        ok=len(e)>=a and len(l)>=b
        why='ok' if ok else 'both' if len(e)<a and len(l)<b else 'early' if len(e)<a else 'late'
        r=dict(id=i,sample=obj['group'],mode=case,n0=n0,n1=n1,
               early=len(e),late=len(l),reason=why,ok=int(ok),
               lo=lo,hi=hi if isfinite(hi) else '',first1='',first2='',
               last1='',last2='',rise1='',rise2='',gain='',above='')
        if ok:
            u,v=map(median,zip(*e))
            w,z=map(median,zip(*l))
            g=min(w/u,z/v)-1
            r.update(first1=u,first2=v,last1=w,last2=z,
                     rise1=w/u-1,rise2=z/v-1,gain=g,
                     above=int(all(x>u and y>v for x,y in l)))
            assert lo<=g<=hi
        rows.append(r)
    return rows


def stats(rows):
    target=next(r for r in rows if r['sample']=='target')
    peers=[r for r in rows if r['sample']=='peer']
    valid=[r for r in peers if r['ok']]
    g=target['gain']
    return dict(mode=target['mode'],gain=g,n=len(valid),above=sum(r['above'] for r in valid),
                reach=sum(r['gain']>=g for r in valid),
                rank=1+sum(r['gain']>g for r in valid),
                median=median(r['gain'] for r in valid),
                guaranteed=sum(r['lo']>=g for r in peers),
                possible=sum(r['hi']=='' or r['hi']>=g for r in peers),
                must_valid=sum(r['lo']>=g for r in valid),
                may_valid=sum(r['hi']=='' or r['hi']>=g for r in valid),
                early=sum(r['early'] for r in peers),n0=sum(r['n0'] for r in peers),
                late=sum(r['late'] for r in peers),n1=sum(r['n1'] for r in peers))


if __name__=='__main__':
    group=load('echo-peers')
    visits=load('echo-peers-visits')
    epochs=load('echo-peers-epochs')
    detail=[]
    table=[]
    for mode in MODES:
        rows=collect(group,visits,epochs,mode)
        result=stats(rows)
        print(result)
        detail+=rows
        table.append(result)
    save('rise',detail)
    save('summary',table)
