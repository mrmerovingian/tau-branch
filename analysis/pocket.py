"""Inverse geometry, infalling characteristics and a finite receiver. G=c=r_s=1."""
from math import sqrt, log1p, exp, inf, pi, isfinite
from pathlib import Path
from functools import lru_cache
import csv

ROOT = Path(__file__).resolve().parents[1]
L, DELTA, D0 = .1, .02, .65**1.5
EMITTER, RECEIVER = 4., .006
RED = sqrt(1-1/EMITTER)


def S(u):
    return 0. if u <= 0 else 1. if u >= 1 else u**3*(10+u*(6*u-15))


def Q(u):
    return 0. if u <= 0 else u-.5 if u >= 1 else u**4*(2.5+u*(u-3))


def dust(t, y):
    d = .65+.3*Q((y-.5)/.3)
    D, dD = d**1.5, 1.5*sqrt(d)*S((y-.5)/.3)
    z = (1-1.5*t/D)**(1/3)
    x, v = y*z*z, -y/(D*z)
    xy = z*z+y*t*dD/(D*D*z)
    vy = -1/(D*z)+y*dD/(D*D)*(1/z+.5*t/(D*z**4))
    return x, v, xy, vy


def dust_v(t, x):
    if x <= dust(t,.5)[0]:
        return -x/(D0-1.5*t)
    if x >= dust(t,.8)[0]:
        return -1/sqrt(x)
    lo, hi = .5, .8
    for i in range(55):
        mid = (lo+hi)/2
        if dust(t,mid)[0] < x:
            lo = mid
        else:
            hi = mid
    return dust(t,hi)[1]


def metric(t, x, H=24):
    """Return B, R and w=Bv for ds²=-dt²+(B dx-w dt)²+R²dΩ²."""
    if t <= 0:
        return 1., x, dust_v(t,x)
    s = DELTA*Q((t-DELTA)/DELTA)
    a, b = exp(H*s), 1+48*s
    def ramp(i):
        return S(x/L-i)
    if x < 2*L:
        B, R, w = a, a*x*(1-ramp(1))+2*L*ramp(1), 0.
    elif x < 3*L:
        B, R, w = a*(1-ramp(2))+b*ramp(2), 2*L, 0.
    elif x < 5*L:
        B, R, w = 1+48*s*(1-ramp(4)), 2*L, -2*ramp(3)
    else:
        B, R, w = 1., 2*L+(x-2*L)*ramp(5), -2+(2-1/sqrt(x))*ramp(5)
    if t < DELTA:
        q = S(t/DELTA)
        return 1., (1-q)*x+q*R, (1-q)*dust_v(t,x)+q*w
    return B, R, w


def flow(f, a, b, initial, n):
    """Classical fourth-order Runge–Kutta, splitting at metric joins."""
    h = (b-a)/n
    state = initial
    def inc(y,scale,k):
        return tuple(v+scale*d for v,d in zip(y,k))
    for j in range(n):
        x = a+j*h
        k1 = f(x,*state)
        k2 = f(x+h/2,*inc(state,h/2,k1))
        k3 = f(x+h/2,*inc(state,h/2,k2))
        k4 = f(x+h,*inc(state,h,k3))
        state = inc(state,h/6,(p+2*q+2*r+s for p,q,r,s in zip(k1,k2,k3,k4)))
    return state


@lru_cache(None)
def compression():
    def ode(t,alpha,beta):
        k = (1-S(t/DELTA))/(D0-1.5*t)
        return k*alpha, alpha
    return flow(ode,0,DELTA,(1.,0.),256)


@lru_cache(None)
def reach(H,t=inf):
    """Comoving light distance from the minimum to t."""
    assert t >= DELTA
    first = flow(lambda u,y:(exp(-H*DELTA*Q((u-DELTA)/DELTA)),),
                 DELTA,min(2*DELTA,t),(0.,),256)[0]
    tail = (exp(-H*.5*DELTA)-exp(-H*(t-1.5*DELTA)))/H if t > 2*DELTA else 0.
    return first+tail


def primitive(x):
    return x-2*sqrt(x)+2*log1p(sqrt(x))


def envelope(y,t,J):
    _,_,xy,vy = dust(t,y)
    return -xy,-vy*J


def route(H,tr,receiver=RECEIVER,n=512):
    alpha,beta = compression()
    xd = receiver+reach(H,tr)
    x0 = alpha*xd+beta
    assert 0 < xd <= x0 < L
    # Within y<=.5 dust is exactly homogeneous. Invert its conformal clock.
    z = 1+(.5-x0)/(2*D0)
    t5 = D0*(1-z**3)/1.5
    ts,J = flow(envelope,.5,.8,(t5,z*z),n)
    xs = dust(ts,.8)[0]
    te = ts+primitive(xs)-primitive(EMITTER)
    rate = exp(-H*DELTA*Q((tr-DELTA)/DELTA)) if isfinite(tr) else 0.
    freq = RED*J*alpha*rate/(1+1/sqrt(xs))
    assert 1 < xs < EMITTER and dust(te,.8)[0] < EMITTER
    return dict(H=H,receiver=receiver,t_r=tr,x_0=x0,t_surface=ts,x_surface=xs,
                t_e=te,proper_e=RED*te,frequency_ratio=freq)


def path(H,tr):
    """Time-ordered graph in areal radius, including the critical ray."""
    row = route(H,tr)
    t0 = row['t_e']
    points = []
    for j in range(101):
        x = EMITTER+(row['x_surface']-EMITTER)*j/100
        points.append((t0+primitive(EMITTER)-primitive(x),x))
    t = row['t_surface']
    for j in range(100):
        t,_ = flow(envelope,.8-.003*j,.8-.003*(j+1),(t,1.),8)
        points.append((t,dust(t,.8-.003*(j+1))[0]))
    for j in range(1,101):
        u = t*(1-j/100)
        z = (1-1.5*u/D0)**(1/3)
        points.append((u,z*z*(row['x_0']+2*D0*(z-1))))
    x = row['x_0']
    for j in range(20):
        x, = flow(lambda u,r:(-1-(1-S(u/DELTA))*r/(D0-1.5*u),),
                  DELTA*j/20,DELTA*(j+1)/20,(x,),12)
        points.append((DELTA*(j+1)/20,x))
    for j in range(1,101):
        u = DELTA+(min(.22,tr)-DELTA)*j/100
        a = exp(H*DELTA*Q((u-DELTA)/DELTA))
        x = RECEIVER+reach(H,tr)-reach(H,u)
        points.append((u,a*x))
    for u,r in points:
        yield dict(H=H,t_r=tr,t=u,R=r)


def write(name,rows):
    rows = list(rows)
    with (ROOT/'data'/(name+'.csv')).open('w',newline='') as f:
        w = csv.DictWriter(f,fieldnames=rows[0],lineterminator='\n')
        w.writeheader()
        w.writerows(rows)
    print(name,len(rows))


if __name__=='__main__':
    write('pocket',(route(H,t) for H in range(18,41) for t in [.04,.05,.06,inf]))
    write('pocket-paths',(p for H in (18,24,32,40) for t in [.04,.05,.06,inf] for p in path(H,t)))
    for t in (.04,.05,.06,inf):
        print(route(24,t))
