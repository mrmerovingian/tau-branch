"""Reconstruction on a random tree. Exact arithmetic for finite binary experiments."""
from fractions import Fraction as F
from collections import defaultdict
from math import sqrt
from transit import save


def merge(left,right):
    # A posterior magnetisation a has conditional likelihood 1 +/- a relative
    # to its marginal. Combining two channels gives joint weight 1+a*b.
    out=defaultdict(F)
    for a,x in left.items():
        for b,y in right.items():
            w=1+a*b
            if not w:continue
            out[(a+b)/w]+=x*y*w
    return dict(out)


def messages(k,p,e,depth):
    theta=1-2*e
    law={F(-1):F(1,2),F(1):F(1,2)}
    yield law
    for _ in range(depth):
        incoming=defaultdict(F)
        if p<1:incoming[F(0)]=1-p
        if p:
            for m,w in law.items():incoming[theta*m]+=p*w
        law={F(0):F(1)}
        for _ in range(k):law=merge(law,incoming)
        assert sum(law.values())==1 and all(law[-a]==b for a,b in law.items())
        yield law


def limits(k,p,e,depth):
    th=1-2*e
    lam=k*p*th**2
    lower=upper2=survive=1.
    def union(u):return u*sum((1-u)**j for j in range(k))
    for n in range(depth+1):
        one=survive*th**n
        yield max(lower,one),min(survive,sqrt(upper2)),one,survive
        lower=lam*lower/(1+(k-1)/k*lam*lower)
        survive=union(p*survive)
        upper2=union(p*th**2*upper2)


def generate():
    table=[]
    for k,p,e,n in [(2,F(4,5),F(1,10),4),(2,F(4,5),F(3,20),4),
                    (3,F(4,5),F(1,10),3),(4,F(1),F(1,4),3)]:
        bounds=limits(k,float(p),float(e),n)
        for i,law in enumerate(messages(k,p,e,n)):
            lo,hi,one,s=next(bounds)
            tv=sum(abs(x)*z for x,z in law.items())
            assert lo-1.e-12<=float(tv)<=hi+1.e-12
            table.append(dict(k=k,p=float(p),error=float(e),n=i,states=len(law),
                exact=str(tv),distance=float(tv),p_correct=float((1+tv)/2),lower=lo,
                upper=hi,common=one,survival=s))
    save('memory.csv',table)
    print('Exact posterior checks',len(table),'rows. Largest support',max(r['states'] for r in table))


if __name__=='__main__':generate()
