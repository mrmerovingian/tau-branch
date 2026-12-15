"""Shared unknown signal calibration, unrelated reference. No fitted model imported."""
from csv import DictReader
from decimal import Decimal as D, localcontext
from fractions import Fraction as F
from math import comb
from pathlib import Path

DATA = Path(__file__).resolve().parents[1]/'data'


def prob(s,z,g):
    return (1+g)*(1+s*z)/(2*(1+s*g*z))


def binom(n,p):
    return [comb(n,i)*p**i*(1-p)**(n-i) for i in range(n+1)]


def bound(x):
    """Rational enclosure of atanh(x) for 0 <= x < 1."""
    assert 0<=x<1
    m = 40
    t = sum(x**(2*j+1)/(2*j+1) for j in range(m))
    return t,t+x**(2*m+1)/((2*m+1)*(1-x*x))


def integer(d,z):
    a,b = bound(z)
    h,j = bound(d)
    n = h//b+1
    if n*a<=j:
        # Resolve the exact boundary d=z used among small cases.
        assert d==z
        return 2
    assert (n-1)*b<=h<=j<n*a
    return n


def lower(d,z):
    n = integer(d,z)
    odds = (1-d)/(1+d)
    gain = ((1+z)/(1-z))**2
    biases = []
    while odds<=(1+d)/(1-d):
        biases.append((odds-1)/(odds+1))
        odds *= gain
    assert len(biases)==n
    assert all(prob(1,z,a)==prob(-1,z,b) for a,b in zip(biases,biases[1:]))
    if d>=z:
        assert prob(1,z,-z)==prob(-1,z,z)==F(1,2)
    for length in (1,2,5,12):
        delta = [F(0)]*(length+1)
        for g in biases:
            pos,neg = (binom(length,prob(s,z,g)) for s in (1,-1))
            delta = [m+(a-b)/n for m,a,b in zip(delta,pos,neg)]
        left = binom(length,prob(-1,z,biases[0]))
        right = binom(length,prob(1,z,biases[-1]))
        assert delta==[(b-a)/n for a,b in zip(left,right)]
        assert sum(abs(x) for x in delta)<=F(2,n)


def decimal(q):
    return D(q.numerator)/q.denominator


def upper(d,z):
    n = integer(d,z)
    h = decimal((1+z)/(1-z)).ln()
    H = decimal((1+d)/(1-d)).ln()/2
    L = 2*H+h
    r = L-n*h
    eps = D('1e-60')
    if abs(r)<eps:
        r = D(0)
    assert 0<=r<h

    def decide(p):
        if p<=0:
            return D(0)
        if p>=1:
            return D(1)
        x = ((decimal(p/(1-p))).ln()+L)/2
        x = min(L,max(D(0),x))
        j = x//h
        return (j+max(0,x-j*h-r)/(h-r))/n

    lip = (L.exp()+2+(-L).exp())/(2*n*(h-r))
    for length in (1,7,21):
        rule = [decide(F(i,length)) for i in range(length+1)]
        assert all(-eps<=x<=y+eps and y<=1+eps for x,y in zip(rule,rule[1:]))
        for j in range(-6,7):
            g = j*d/6
            last = D(-1)
            for true_z in (z,(1+z)/2):
                a,b = (prob(s,true_z,g) for s in (1,-1))
                gap = decide(a)-decide(b)
                if true_z==z:
                    assert abs(gap-1/D(n))<eps
                assert gap>=1/D(n)-eps
                plus,minus = binom(length,a),binom(length,b)
                actual = sum(p*decimal(x-y) for p,x,y in zip(rule,plus,minus))
                assert actual>=last-eps and abs(actual-gap)<=lip/D(length).sqrt()+eps
                last = actual


def main():
    with (DATA/'comoving-counts.csv').open() as stream:
        rows = [r for r in DictReader(stream) if r['bias']=='0.2' and r['k']=='0'
                and r['err']=='0.05' and F(r['x'])==F(29,32)]
    row, = rows
    d = F(row['bias'])
    for key,n in [('lo',27448139),('hi',153122)]:
        assert integer(d,F(row[key]))==n
    with localcontext() as ctx:
        ctx.prec = 80
        for pair in [(F(0),F(1,5)),(F(1,8),F(1,4)),(F(1,3),F(1,3)),
                     (F(1,2),F(1,7)),(F(2,3),F(1,10))]:
            lower(*pair)
            upper(*pair)
        for key in ('lo','hi'):
            upper(d,F(row[key]))
    print('Exact mixture telescoping, monotone rules, finite risks and both J-count scales OK')


if __name__=='__main__':
    main()
