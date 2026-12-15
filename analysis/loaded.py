"""Smooth optical reference and exact spherical initial constraint for a gravitating packet.

The family A!=0 solves the initial constraints. Optical times below belong to A=0.
No finite-amplitude propagation threshold is inferred from initial masses.
"""
from functools import lru_cache
from math import cos, sqrt, pi, exp, fsum
from pathlib import Path
import csv
if __package__:
    from .pocket import DELTA, D0, RECEIVER, EMITTER, RED, primitive, flow
else:
    from pocket import DELTA, D0, RECEIVER, EMITTER, RED, primitive, flow

ROOT = Path(__file__).resolve().parents[1]
ETA = 1/4096
AMPLITUDES = (0.,1e-8,3e-8,1e-7,3e-7,1e-6,3e-6,1e-5,3e-5,1e-4)
TRACKS = (18,24,32,40)


def shape(z):
    if not 0 < z < 1:
        return 0.,0.
    p = 4*z*(1-z)
    f = exp(1-1/p)
    return f, f*4*(1-2*z)/(p*p) if f else 0.


def gauss(n):
    """Gauss-Legendre nodes and weights on (0,1)."""
    for i in range(n):
        r = cos(pi*(i+.75)/(n+.5))
        for _ in range(15):
            p,q = 1.,r
            for j in range(2,n+1):
                p,q = q,((2*j-1)*r*q-(j-1)*p)/j
            dq = n*(p-r*q)/(1-r*r)
            step = q/dq
            r -= step
            if abs(step)<3e-16:
                break
        yield (r+1)/2,1/((1-r*r)*dq*dq)


NODES = tuple(gauss(96))
I = fsum(w*shape(x/2)[0] for x,w in NODES)
C = 4*pi/ETA*fsum(w*shape(x/2)[1]**2 for x,w in gauss(256))


@lru_cache(maxsize=12000)
def moments(z):
    if z <= 0:
        return 0.,0.
    if z >= 1:
        return 1.,z-.5
    if z>.5:
        s,q = moments(1-z)
        return 1-s,z-.5+q
    vals = [w*shape(x*z)[0] for x,w in NODES]
    return z/I*fsum(vals),z*z/I*fsum(b*(1-x) for b,(x,_) in zip(vals,NODES))


def smooth_ray(H,t=.05,n=512):
    """Backward integration on the smooth zero-amplitude spacetime."""
    def switch(u,a,b):
        k = (1-moments(u/DELTA)[0])/(D0-1.5*u)
        return k*a, a
    alpha,beta = flow(switch,0,DELTA,(1.,0.),n)
    first = DELTA*fsum(w*exp(-H*DELTA*moments(x)[1]) for x,w in NODES)
    later = (exp(-H*DELTA/2)-exp(-H*(t-1.5*DELTA)))/H
    x0 = alpha*(RECEIVER+first+later)+beta
    z5 = 1+(.5-x0)/(2*D0)
    t5 = D0*(1-z5**3)/1.5
    def dust(y,t,J):
        s,q = moments((y-.5)/.3)
        d = .65+.3*q
        D,dD = d**1.5,1.5*sqrt(d)*s
        z = (1-1.5*t/D)**(1/3)
        xy = z*z+y*t*dD/(D*D*z)
        vy = -1/(D*z)+y*dD/(D*D)*(1/z+.5*t/(D*z**4))
        return -xy,-J*vy
    ts,J = flow(dust,.5,.8,(t5,z5*z5),n)
    xs = (.8**1.5-1.5*ts)**(2/3)
    v = ts+primitive(xs)-primitive(EMITTER)
    return dict(H=H,t_i=v-ETA/2,t_r=t,x_0=x0,x_surface=xs,v=v,
                ratio=RED*J*alpha*exp(-H*(t-1.5*DELTA))/(1+1/sqrt(xs)))


def constraint(A,n=2048,trace=None):
    """Integrate μ=(m−1/2)/A² to avoid subtracting nearly equal numbers."""
    def rhs(z,r,mu):
        f,df = shape(z)
        dr = ETA*(1+1/sqrt(r))
        fp = df/dr
        m = .5+A*A*mu
        U = -sqrt(2*m/r)
        B = 1-2*m/r
        source = (1-U)*fp*fp-B*f*fp/r+.5*B*(f/r)**2
        return dr,4*pi*source*dr
    r,mu = 4.,0.
    count = 128
    assert n%count==0
    for i in range(count+1):
        z = i/count
        if i:
            r,mu = flow(rhs,z-1/count,z,(r,mu),n//count)
        if trace is not None:
            f,df = shape(z)
            trace.append(dict(A=A,z=z,r=r,F=f,mu=mu,mass_added=A*A*mu,
                              inward_velocity=-sqrt((1+2*A*A*mu)/r)))
    a2=A*A
    low = C/(1+pi*a2/4)
    high = (C+3*pi*ETA/32)/(1-C*a2/3)
    assert C*a2 < .01
    return dict(A=A,added=a2*mu,fraction=2*a2*mu,mu=mu,lower=low,upper=high,r_end=r)


def export(name,records):
    rows = list(records)
    with (ROOT/'data'/(name+'.csv')).open('w',newline='') as stream:
        w = csv.DictWriter(stream,fieldnames=rows[0],lineterminator='\n')
        w.writeheader()
        w.writerows(rows)
    print(name,len(rows))


if __name__=='__main__':
    print('Smooth ramp normalization, leading derivative term',I,C)
    trace=[]
    export('loaded',(constraint(a,trace=trace) for a in AMPLITUDES))
    export('loaded-shell',trace)
    export('loaded-rays',(smooth_ray(h,t) for h in TRACKS for t in (.04,.05,.06)))
