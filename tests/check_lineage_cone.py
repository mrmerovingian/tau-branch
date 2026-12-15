"""Independent geometry, exact small trees and high-precision moment iteration."""
from csv import DictReader
from decimal import Decimal as D,localcontext
from fractions import Fraction as Q
from itertools import combinations_with_replacement, product
from math import exp, factorial, fsum, isclose, log, prod
from pathlib import Path

DATA = Path(__file__).resolve().parents[1]/'data'


def rows(name):
    with (DATA/('lineage-cone'+name+'.csv')).open() as f:
        return list(DictReader(f))


def close(x,y):
    assert isclose(float(x),float(y),rel_tol=2e-12,abs_tol=2e-14),(x,y)


def geometry():
    points = rows('-window')
    times = {i/100 for i in range(201)}|{log(31/20),log(8/5),log(2),log(4)}
    for p in points:
        ht = float(p['ht'])
        times.remove(ht)
        # Light emitted at distance y is at signed proper distance 1-(1-y)exp(ht).
        z = exp(ht)
        close(p['reach'],(z-1)/z)
        close(p['aperture'],(z-31/32)/z)
        assert int(p['inside'])==(1-5*z/8<=1/32+1.e-13)
        assert int(p['hit'])==(5*z/8>=1-1.e-13)
        assert int(p['neighbour'])==(z/4>=1-1.e-13)
    assert not times
    L = Q(3,4)
    radius = Q(1,32)
    centres = [Q(0)]
    for n in range(1,12):
        offset = L/2**(n+1)
        children = [x+sign*offset for x in centres for sign in (-1,1)]
        for i,y in enumerate(children):
            j = i//2
            assert abs(y-centres[j])*2**(n-1)+3*radius/2<Q(1,2)
            for u in (j-1,j+1):
                if 0<=u<len(centres):
                    assert abs(y-centres[u])*2**(n-1)-3*radius/2>Q(1,2)
        accessible = [i for i,x in enumerate(children) if abs(x)*2**n-radius<1]
        assert accessible==[2**(n-1)-1,2**(n-1)]
        assert all(abs(children[i])*2**n+radius<Q(1,2) for i in accessible)
        centres = children


def exhaustive(n,m,p,e,local):
    # Enumerate absent, plus and minus outcomes along every retained branch.
    laws = [(1.,0.),(0.,1.)]
    for i in range(n,0,-1):
        edge = [(1-p,1-p)]
        edge.extend((p*((1-e)*x+e*y),p*(e*x+(1-e)*y)) for x,y in laws)
        sectors = m if local and i>1 else 2*m
        laws = []
        # Sibling permutations have identical likelihoods under either root sign.
        for indices in combinations_with_replacement(range(len(edge)),sectors):
            copies = factorial(sectors)//prod(factorial(indices.count(k)) for k in set(indices))
            laws.append(tuple(copies*prod(edge[j][s] for j in indices) for s in (0,1)))
    close(fsum(x for x,y in laws),1)
    close(fsum(y for x,y in laws),1)
    return .5*fsum(max(x,y) for x,y in laws)


def profile(n,m,p,t,local):
    sizes = [2*m]+[m if local else 2*m]*(n-1)
    inverse = D(1)
    cost = D(0)
    for count in sizes:
        cost += (1-1/D(count))*inverse
        inverse /= count*p*t*t
    extinct = none = D(0)
    for count in reversed(sizes):
        extinct = (1-p+p*extinct)**count
        none = (1-p*t*t*(1-none))**count
    S = 1-extinct
    if local and m==1:
        close(S,1-(1-p**n)**2)
        return S,(1+S*t**n)/2,(1+S*t**n)/2
    a = max(1/(inverse+cost),S*t**n)
    b = min(S,(S*(1-none)).sqrt())
    return S,(1+a)/2,(1+b)/2


def main():
    geometry()
    choices = {(D('.8'),D('.1')),(D(1),D('.1')),(D('.8'),D('.2')),(D(1),D(0))}
    todo = set(product(range(1,129),(1,2),choices))
    with localcontext() as ctx:
        ctx.prec = 95
        for r in rows(''):
            n,m = int(r['n']),int(r['m'])
            p,e = D(r['p']),D(r['e'])
            todo.remove((n,m,(p,e)))
            t = 1-2*e
            close(t,r['theta'])
            close(m*p*t*t,r['lambda_local'])
            close(2*m*p*t*t,r['lambda_all'])
            assert (int(r['addresses']),int(r['total']),int(r['visible']))==(2**n,(2*m)**n,2*m**n)
            close((2*m*p)**n,r['mean_all'])
            close(2*(m*p)**n,r['mean_local'])
            close((1+t**n)/2,r['conditional'])
            cut = max(n-3,1)
            assert cut==int(r['cut'])
            close(r['stored_hi'],profile(cut,m,p,t,True)[2])
            sa,a,b = profile(n,m,p,t,False)
            sl,c,d = profile(n,m,p,t,True)
            for key,v in zip(('survival_all','all_lo','all_hi','survival_local','local_lo','local_hi'),
                             (sa,max(a,c),b,sl,c,d)):
                close(v,r[key])
            if n<=2 or n==3 and m==1:
                full,local = (exhaustive(n,m,float(p),float(e),x) for x in (False,True))
                assert float(c)-1e-12<=local<=float(d)+1e-12 and local<=full+1e-12
                assert float(max(a,c))-1e-12<=full<=float(b)+1e-12
    assert not todo
    print('205 causal windows, 1024 tree bounds, dyadic geometry and small-tree likelihoods OK')


if __name__=='__main__':
    main()
