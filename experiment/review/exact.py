"""Rational enclosures and an independent proof check for the finite ray bound.
Run with Python 3.10+ without -O. No imported project code, no float arithmetic.
"""
from fractions import Fraction as R
from math import factorial
from json import dumps

if not __debug__:
    raise SystemExit('Run without -O')

def alg(x, G, s):
    u, w = G*s*s/2, 1-(1-x)*s
    assert 0 < x < 1 and 0 <= u <= 1 and 0 < s <= 1
    return s*(1-u/3+u*u/20)+(1-u/2)**2*(1-s)*(w*w+x*w+x*x)/(3*w*w)

def trig(t, odd):
    # S_13 <= sin or cos <= S_14, Taylor term index starts at zero.
    assert 0 <= t <= 1
    a = [(-1)**i * t**(2*i+odd)/factorial(2*i+odd) for i in range(15)]
    return sum(a[:-1]), sum(a)

def case():
    x, G, s = R(1,2), R(2), R(1,2)
    d = 1-x
    w = lambda t: 1-d*t
    def sign(t):
        cl, ch = trig(t,0)
        sl, sh = trig(t,1)
        if d*cl > w(t)*sh:
            return 1
        if d*ch < w(t)*sl:
            return -1
        raise ArithmeticError("Uncertified sign")
    a, b = R(0), R(1)
    assert sign(a) == 1 and sign(b) == -1
    for _ in range(60):
        m=(a+b)/2
        if sign(m) == 1:
            a=m
        else:
            b=m
    assert sign(a) == 1 and sign(b) == -1
    # omega = 1. sin increases, cos decreases on [0,1].
    cl, ch = trig(b,0)[0], trig(a,0)[1]
    sl, sh = trig(a,1)[0], trig(b,1)[1]
    tail = lambda t: (1-t)*(w(t)**2+w(t)*x+x*x)/3
    lo = (a+sl*cl)/2 + (cl/w(a))**2 * tail(b)
    hi = (b+sh*ch)/2 + (ch/w(b))**2 * tail(a)
    I0, A = (1+x+x*x)/3, alg(x,G,s)
    assert 0 < I0 < A < lo < hi < 1
    assert A * R(6,5)**2 > 1 and I0 * R(6,5)**2 < 1
    def decimal(k):
        return f"{k//10**14}.{k%10**14:014d}"
    def enclose(p,q):
        l, h = p*10**14//1, q*10**14//1+1
        assert R(decimal(l)) <= p <= q <= R(decimal(h))
        return decimal(l), decimal(h)
    def radius(l,h):
        a,b = 0, 2*10**14
        while b-a > 1:
            k = (a+b)//2
            if R(k,10**14)**2*h < 1:
                a=k
            else:
                b=k
        b += 1
        assert R(decimal(a))**2*h < 1 < R(decimal(b))**2*l
        return decimal(a),decimal(b)
    return dict(x=str(x), G=str(G), s=str(s), I0=str(I0), B=radius(I0,I0),
                I_algebraic=str(A), product_6_over_5=str(A*R(6,5)**2),
                bound_algebraic=radius(A,A), delta=enclose(a,b),
                I=enclose(lo,hi), ray_supremum=radius(lo,hi))

def readout():
    # cos(0.153) >= q, sin(x) >= 1 - (pi/2-x)^2/2
    # for the relevant supports, using 3.141 < pi < 22/7.
    q=1-R(153,1000)**2/2
    sine=1-(R(11,7)-R(1547,1000))**2/2
    assert q>R(98,100) and sine>R(999,1000)
    # cosh(t)-1 <= (t^2/2)/(1-t^2/2), since (2n)! >= 2^n
    t2=R(1,20)**2*2/q**2
    assert 0<t2<2
    lower=R(98,100)*(R(3,2000)*R(999,1000)-R(5,1000)*t2/(2-t2))
    assert lower>R(145,100000)
    c=R(168,1000)
    derivative=R(103,100)/c+(R(103,100)*R(15525,10000)+R(16,100))/c**2
    late=c*(R(999,1000)-R(5,1000)*70)
    assert derivative<70 and late>R(109,1000)
    return dict(sphere_linear_lower=str(lower), receiver_linear_lower=str(late),
                derivative_upper=str(derivative))

if __name__ == "__main__":
    print(dumps(dict(ray=case(), sign=readout()), indent=2))
