"""A fixed-epoch forecast, varying only the period. No reselection of phase.
The numerator of GLS is piecewise linear in dP, the denominator is quadratic.
"""
import csv
from math import floor, sqrt
if __package__:
    from . import holdout as ho
else:
    import holdout as ho

P=86400
K=1565
EPOCH=K*P+73650
LOW,HIGH=-.5,.5


def model(sec,series):
    w=ho.STEP[sec]
    # The nearest edge, rising for j even and falling for j odd,
    # remains the only possible crossing within a single exposure.
    events=[]
    cuts={LOW,HIGH}
    for row in series:
        t=row[0]['hjd']-EPOCH
        j=floor(2*t/P+.5)
        k=j/2
        a=t-k*P
        assert abs(a)+abs(k)*HIGH+w/2<(P-HIGH)/2
        slope=(-1 if j%2 else 1)/w
        events.append((a,k,slope))
        if k:
            for sign in (-1,1):
                x=(a+sign*w/2)/k
                if LOW<x<HIGH:
                    cuts.add(x)
    ids={id(row):j for j,row in enumerate(series)}
    groups=[(b,[ids[id(row)] for _,row in b.pairs]) for b in ho.blocks(series,sec)]
    def point(d):
        return [min(1,max(0,.5+(a-k*d)*slope)) for a,k,slope in events]

    def piece(l,h):
        # Local coordinate u=(d-l)/(h-l), in [0,1].
        L=point(l)
        V=[x-y for x,y in zip(point(h),L)]
        n0=n1=m0=m1=m2=0.
        terms=[]
        for b,idx in groups:
            def vector(v):
                return [v[k]-v[k-1] for k in idx]
            A,B=vector(L),vector(V)
            terms.append((ho.dot(A,b.weights),ho.dot(B,b.weights)))
            n0+=terms[-1][0]
            n1+=terms[-1][1]
            a=b.residual(b.whiten(A))
            z=b.residual(b.whiten(B))
            m0+=ho.dot(a,a)
            m1+=2*ho.dot(a,z)
            m2+=ho.dot(z,z)
        vertex=min(1,max(0,-.5*m1/m2)) if m2 else 0
        minimum=m0+vertex*(m1+vertex*m2)
        assert minimum>1
        return dict(sector=sec,low=l,high=h,n0=n0,n1=n1,m0=m0,m1=m1,m2=m2,
                    minimum=minimum,terms=terms)
    cuts=sorted(cuts)
    return [piece(l,h) for l,h in zip(cuts,cuts[1:])]


def fit(row,d):
    u=(d-row['low'])/(row['high']-row['low'])
    return (row['n0']+u*row['n1'])/(row['m0']+u*(row['m1']+u*row['m2']))


def search(pieces):
    # Standardisation by the conditional variance of a signed block sum.
    # On one cell the derivative vanishes at most once unless flat.
    full=2**len(pieces[0]['terms'])
    assert full==1024
    signs=[tuple(1-2*((index>>j)&1) for j in range(10)) for index in range(full)]
    best=[(-float("inf"),None)]*full
    def evaluate(row,sgn,u):
        z=[i+j*u for i,j in row['terms']]
        return ho.dot(z,sgn)/sqrt(ho.dot(z,z))
    history=[]
    for row in pieces:
        A,B=map(list,zip(*row['terms']))
        c,d,e=ho.dot(A,A),2*ho.dot(A,B),ho.dot(B,B)
        low,high=row['low'],row['high']
        t=min(1,max(0,-.5*d/e)) if e else 0
        assert c+t*(d+e*t)>1.e-12
        for i,sgn in enumerate(signs):
            a,b=ho.dot(A,sgn),ho.dot(B,sgn)
            denom=b*d-2*a*e
            candidate=(a*d-2*b*c)/denom if denom else -1.
            for u in ((0.,1.,candidate) if 0<candidate<1 else (0.,1.)):
                z=(a+u*b)/sqrt(c+u*(d+u*e))
                if z>best[i][0]:
                    best[i]=(z,low+(high-low)*u)
        history.append(dict(low=low,high=high,c=c,d=d,e=e,
                            **{k+str(j):v for j,pair in enumerate(row["terms"]) for k,v in zip("ab",pair)}))
    obs,x=best[0]
    row=next(p for p in pieces if p["low"]<=x<=p["high"])
    u=(x-row['low'])/(row['high']-row['low'])
    raw=sum(evaluate(row,sgn,u)>=obs-1.e-10 for sgn in signs)
    ranks=[dict(mask=i,peak=z,drift=t,wins=int(z>=obs-1.e-10)) for i,(z,t) in enumerate(best)]
    corrected=sum(r['wins'] for r in ranks)
    print('continuum maximum, shift, b, raw, corrected',obs,x,fit(row,x),raw,corrected)
    ho.write('-orbit',ranks)
    ho.write('-pieces',history)


def main():
    with (ho.DATA/'holdout.csv').open() as f:
        r=next(csv.DictReader(f))
        assert r['mode']=='base' and (int(r['i'])+.5)*P/288==EPOCH-K*P
    data=ho.observations()
    models={s:model(s,x) for s,x in data.items()}
    allrows=[]
    for sec,entries in models.items():
        roots=[]
        for row in entries:
            allrows.append({k:v for k,v in row.items() if k!='terms'})
            if row['n0']*(row['n0']+row['n1'])<0:
                roots.append(row['low']-(row['high']-row['low'])*row['n0']/row['n1'])
        print('sector, pieces, roots, extrema at knots, min curvature',sec,len(entries),roots,
              min(fit(q,q[k]) for q in entries for k in ('low','high')),
              max(fit(q,q[k]) for q in entries for k in ('low','high')),
              min(q['minimum'] for q in entries))
    ho.write('-drift',allrows)
    search(models[91])
    for d in [-.5,-.2,-.1,-.05,0,.05,.1,.2,.5]:
        print(d,[fit(next(q for q in xx if q['low']<=d<=q['high']),d) for xx in models.values()])


if __name__=='__main__':
    main()
