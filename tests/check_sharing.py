"""Independent loss, number sectors, exhaustive polynomial codes and optimality."""
from collections import Counter
from csv import DictReader
from fractions import Fraction as Q
from itertools import combinations,product
from math import comb,sqrt
from pathlib import Path
import sys

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from analysis.sharing import optimum,vertices,minimum


def read(name):
    with (ROOT/'data'/(name+'.csv')).open() as f:
        return list(DictReader(f))


def check_code():
    # 6 labels, each one of 7 internal modes. All recipients of the same size.
    for t in (4,5):
        words=[[tuple((bit+sum(c*x**j for j,c in enumerate(v,1)))%7 for x in range(1,7))
                for v in product(range(7),repeat=t-1)] for bit in (0,1)]
        for k in range(7):
            for s in combinations(range(6),k):
                u,v=(Counter(tuple(w[j] for j in s) for w in family) for family in words)
                if k<t:
                    assert u==v
                else:
                    assert u.keys().isdisjoint(v)
    # Knowing the top r coefficients reduces the required number of shares by r.
    for r in range(1,4):
        for k in range(1,7):
            def collect(bit):
                return Counter((v[3-r:],tuple((bit+sum(c*x**j for j,c in enumerate(v,1)))%7
                                for x in range(1,k+1))) for v in product(range(7),repeat=3))
            a,b=collect(0),collect(1)
            assert (a==b)==(k<4-r)
            assert a.keys().isdisjoint(b)==(k>=4-r)
    assert 1-Q(4,5)**6/2==Q('.868928')
    # Also test the nonuniform joint loss geometry: all arrive or none.
    assert Q(9,10)*Q(1,5)/Q(4,5)>Q(1,50)


def dp(n,a):
    b=[1]
    for _ in range(n):
        b=[(100-a)*x+a*y for x,y in zip([*b,0],[0,*b])]
    return b


def check_tables():
    cache={}
    def table(n,a):
        if (n,a) not in cache:
            b=dp(n,a)
            q=100**n
            tails=[(Q(sum(b[k:]),q),Q(sum(b[:n+1-k]),q)) for k in range(n+1,0,-1)]
            assert tails==[(Q(r,q),Q(e,q)) for r,e,t in vertices(n,a)]
            cache[n,a]=tails
        return cache[n,a]
    def bound(n,a):
        # Independent lower supporting line at the constraint.
        data=table(n,a)
        goal=Q(9,10)
        for (r,e),(s,f) in zip(data,data[1:]):
            if r<goal<=s:
                slope=(f-e)/(s-r)
                assert slope>=0 and all(y-e>=slope*(x-r) for x,y in data)
                return e+slope*(goal-r)
    rows=read('sharing-limits')
    assert [int(r['n']) for r in rows]==[277,68,30,17,10,6,5,3,2,1,1,1]
    for r in rows:
        a,n=int(r['pct']),int(r['n'])
        z=bound(n,a)
        prev=bound(n-1,a) if n>1 else None
        assert z<=Q(1,50) and (prev is None or prev>Q(1,50))
        assert float((1+z)/2)==float(r['pe'])
        assert minimum(a)==n
        e,t,u,w=optimum(n,a)
        assert (e,t,u,float(w))==(z,int(r['high']),int(r['low']),float(r['weight']))
    for r in read('sharing'):
        a,n=int(r['pct']),int(r['n'])
        b=table(n,a)
        assert float((1+b[-1][0])/2)==float(r['maxp'])
        assert float((1+b[-1][1])/2)==float(r['repeat'])
        z=optimum(n,a)
        if z is None:
            assert r['pe']=='' and b[-1][0]<Q(9,10)
        else:
            e,t,u,w=z
            x,y=b[n+1-t]
            j,k=b[n+1-u]
            assert x*(1-w)+w*j==Q(9,10) and y*(1-w)+w*k==e
            assert float((1+e)/2)==float(r['pe'])
    for r in read('sharing-front'):
        n,a=int(r['n']),int(r['pct'])
        x,y=table(n,a)[n+1-int(r['t'])]
        assert (float((1+x)/2),float((1+y)/2))==(float(r['pr']),float(r['pe']))
    assert optimum(6,80)==(Q(1689,100000),5,4,Q(1529,1536))
    assert optimum(5,80)[0]==Q(237,5000)
    assert optimum(5,30,target=Q(1,5))[0]>Q(1,5)
    assert minimum(50) is None


def check_quantum():
    import numpy as np
    rng=np.random.default_rng(46)
    for n in range(1,7):
        # Two-mode sector |j,n-j>. Compare actual Kraus blocks and qubit partial traces.
        states=[]
        for _ in range(2):
            x=rng.normal(size=(n+1,3))+1j*rng.normal(size=(n+1,3))
            rho=x@x.conj().T
            states.append(rho/np.trace(rho))
        diff=states[0]-states[1]
        sym=np.zeros((2**n,n+1))
        for j in range(2**n):
            s=j.bit_count()
            sym[j,s]=1/sqrt(comb(n,s))
        full=sym@diff@sym.T
        distances=[]
        for k in range(n+1):
            d=2**k
            x=full.reshape(d,2**(n-k),d,2**(n-k))
            part=np.trace(x,axis1=1,axis2=3)
            trace=np.abs(np.linalg.eigvalsh(part)).sum()/2
            distances.append(trace)
            for a in [0,.2,.5,.8,1]:
                block=np.zeros((k+1,k+1),complex)
                for j in range(n-k+1):
                    h=n-k-j
                    K=np.zeros((k+1,n+1))
                    for i in range(k+1):
                        K[i,i+j]=sqrt(comb(i+j,j)*comb(n-i-j,h)*a**k*(1-a)**(n-k))
                    block+=K@diff@K.T
                weight=comb(n,k)*a**k*(1-a)**(n-k)
                assert abs(np.abs(np.linalg.eigvalsh(block)).sum()/2-weight*trace)<2e-14
        assert min(np.diff(distances))>=-1e-14


if __name__=='__main__':
    check_code()
    check_tables()
    check_quantum()
    print('Validated all 4- and 5-of-6 shares, two-mode quantum reductions and exact threshold certificates.')
