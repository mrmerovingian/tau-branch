"""Independent RK4 evolution, field equations and rational causal estimates."""
import csv
import sys
from fractions import Fraction as F
from math import exp, log, sinh, tanh, sqrt
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from analysis.expansion import proof, S


def weight(z):
    if z<=0:
        return 1.,0.
    if z>=1:
        return 0.,0.
    l = exp(-1/(1-z))
    r = exp(-1/z)
    c = l/(l+r)
    return c,-l*r*((1-z)**-2+z**-2)/(l+r)**2


def coefficients(t):
    y = tanh(3*t)
    vel = 3*(1-y*y)
    u = 8*y-3
    s,ds = weight(16*y-8)
    m,dm = weight(16*y-9)
    p = (140-u-59*u*u)/80
    q = p*s
    dq = vel*(-(1+118*u)*s/10+16*ds*p)
    H = (1-q)/y
    Hd = -(dq+vel*H)/y
    g = -2*q/y
    gd = -(2*dq+vel*g)/y
    n = 2*(vel-q)/y**2
    k0 = -2*Hd-3*H*H
    k1 = -2*Hd-3*H*g
    k2 = n*(1+3*m)-k1+gd-6*H*g-1.5*g*g
    return H,Hd,g,gd,k0,k1,k2


def near(a,b,tol=1e-9):
    assert abs(a-b)<tol,(a,b)


def derivative(t,u):
    h = coefficients(t)[0]
    return (h*u[0],1/u[0])


def move(y,d,k):
    return (y[0]+k*d[0],y[1]+k*d[1])


def step(u,t,h):
    a = derivative(t,u)
    b = derivative(t+h/2,move(u,a,h/2))
    c = derivative(t+h/2,move(u,b,h/2))
    d = derivative(t+h,move(u,c,h))
    return tuple(x+h*(a[j]+2*b[j]+2*c[j]+d[j])/6 for j,x in enumerate(u))


def compare():
    with (ROOT/'data/expansion.csv').open() as f:
        table = [{k:float(v) for k,v in r.items()} for r in csv.DictReader(f)]
    assert len(table)==1473
    near(table[0]['t'],log(5/3)/6)
    for x,y in zip(coefficients(table[0]['t']),[-.1,-130.5,-8.2,-171,260.97,258.54,-306.52]):
        near(x,y)
    u,t = (1.,0.),table[0]['t']
    for i,r in enumerate(table):
        assert r['i']==i and (i==0 or r['t']>t)
        n = 32
        h = (r['t']-t)/n
        for j in range(n):
            u = step(u,t+j*h,h)
        t = r['t']
        near(u[0],r['a'],3e-8)
        near(u[1],r['eta'])
        near(r['y'],tanh(3*t))
        near(r['r'],.5+table[1344]['eta']-u[1])
        near(r['remaining']+r['eta'],table[0]['remaining'])
        H,Hd,g,gd,k0,k1,k2 = coefficients(t)
        near(3*H**2,k1-k0+3*H*g)
        near(-2*Hd,k1+3*H*g)
        near(g,r['g'])
        near(H,r['H'])
        near(r['HR'],H*r['r']*r['a'])
        assert H<0 if i<512 else H>-1e-10
        near(r['D'],k1+k2-gd+6*H*g+1.5*g*g)
        near(r['N'],k1+gd+4*H*g-.5*g*g)
        near(r['N'],r['cs2']*r['D'])
        assert r['N']>0 and .25<=r['cs2']<=1
        if i>=736:
            near(k0,k1/2-3)
            near(k1,6/sinh(3*t)**2)
            near(k2,0)
            near(g,0)
        if i==512:
            near(H,0)
            near(Hd,53.55)
    near(table[1344]['a'],5)
    near(table[-1]['a'],125)
    near(table[-1]['remaining'],1/125,1e-12)


def bounds():
    p = proof()
    # Quadratic before the cutoff, q monotone once u>=1.
    assert F(7,4)+F(1,80*4*59)<F(176,100)<3*(1-F(9,16)**2)
    assert F(140,80)-F(59,80)*F(9,4)-F(3,160)>0
    # Integral of |a''/a| in conformal time. dt/dy and total variation estimates.
    t_early = F(5,16)/(3*(1-F(9,16)**2))
    variation = 4*(2*F(176,100)-F(41,40))+4-F(16,9)
    assert variation+32*t_early+10<30
    assert p['ad'].hi<S and p['c'].hi<2*S
    assert p['d'].lo*1000>943*S and p['d'].hi*1000<945*S
    assert p['total'].hi*1000<1145*S
    assert 199*S<p['tail'].lo*1000 and p['tail'].hi*5<S
    ell = F(1,10000)
    gamma = (F(2,100)+ell)*15
    assert (1-2*gamma)/(1-gamma)>F(1,2)
    b = (F(144,100)-ell)/4 # B0/ell
    assert b*(1-30*ell)/(1-15*ell)/(5*F(1,2))>F(14,100)
    # Future comparisons at a=125 for all r in [0.319,0.320].
    assert F(319,1000)+F(199,1000)-F(1,2)>2*F(1,125)
    assert F(18,100)/(F(199,1000)-F(1,125))<F(95,100)
    assert 1+F(2,125**6)<F(101,100)**2
    assert b/2*(1-F(101,300))/125/F(32,100)>F(27,10000)
    assert F(1445,1000)+F(102,100)*F(1145,1000)<F(28,10)


if __name__=='__main__':
    compare()
    bounds()
    print('1473 states, independent RK4, action and cone coefficients, conformal horizons, two signal bounds OK')
