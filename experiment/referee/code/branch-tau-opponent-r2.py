"""Independent inverse thresholds by a single tangent parameter.

Run stand-alone. Python 3 standard library. Sign comparisons use rational bounds
for atan via addition and fixed point directed rounding, with no decimal input.
"""
from fractions import Fraction as F
from math import isqrt

def atan_small(t):
    assert abs(t)<=F(1,2)
    if t<0:
        l,r=atan_small(-t)
        return -r,-l
    # 48 terms, even partial sum is a lower bound, next term < 2^-97.
    m=10**40
    a,b=t.numerator,t.denominator
    n,d=a*m,b
    val=0
    for j in range(48):
        val+=n//(d*(2*j+1))
        n*=-a*a
        d*=b*b
    return F(val,m), F(val+48,m)+F(1,2**97)

pref=atan_small(F(1,2))
def atan(t):
    u,v=atan_small((2*t-1)/(t+2))
    return u+pref[0], v+pref[1]

def integr(t,end):
    q,Q=atan(t)
    assert q>0 and Q*t<1
    a=1+t*t
    if end:
        return (1+t/(a*Q))/2,(1+t/(a*q))/2
    p,P=1+t*q,1+t*Q
    return 1-(4/p+P*P)/(12*a),1-(4/P+p*p)/(12*a)

def g(t,end):
    q,Q=atan(t)
    if end:
        return 2*q*q,2*Q*Q
    return (q+1/t)**2/2,(Q+1/t)**2/2

def solve(fn,goal):
    a,b=F(1,16),F(9,8)
    assert fn(a)[1]<goal<fn(b)[0]
    for _ in range(76):
        h=(a+b)/2
        l,r=fn(h)
        if goal>r: a=h
        elif goal<l: b=h
        else: raise ArithmeticError("Unresolved root")
    return a,b

def br(x,y):
    scale=10**19
    def text(i):
        return f"{i//scale}.{i%scale:019d}"
    return text(x*scale//1),text(-((-y*scale)//1))

results={}
for i in (110,115,120,125,130):
    end=(i==110)
    def ix(t):
        u,v=integr(t,end)
        return (-v,-u) if end else (u,v)
    a,b=solve(ix,F((-1 if end else 1)*10000,i*i))
    lo,hi=(g(a,end)[0],g(b,end)[1]) if end else (g(b,end)[0],g(a,end)[1])
    results[i]=lo,hi
    print(i,"G",*br(lo,hi))
v,V=results[130]
u,U=results[120]
print("ratio",*br(v/U,V/u))
def minusG(t):
    u,v=g(t,False)
    return -v,-u
a,b=solve(minusG,-2)
I,J=integr(a,False)[0],integr(b,False)[1]
print("G=2 delta",*br(atan(a)[0],atan(b)[1]))
scale=10**24
print("G=2 radius",*br(F(isqrt(scale**2//J),scale),F(isqrt(scale**2//I)+1,scale)))

