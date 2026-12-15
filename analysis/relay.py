"""Outgoing horizon and an incoming scalar launched in the visible region.

The exterior with the pulse is exact, including the mass change. Inside x=.9
the plotted incoming path is only the zero-amplitude reference. A finite
threshold for continuity of the nonlinear detector is not inferred here.
"""
import csv
from functools import lru_cache
from math import sqrt, exp, log, pi, fsum
from pathlib import Path

if __package__:
    from .loaded import gauss, moments, shape, C, ETA, D0, DELTA, flow, primitive
else:
    from loaded import gauss, moments, shape, C, ETA, D0, DELTA, flow, primitive

DATA=Path(__file__).resolve().parents[1]/'data'
T=1.2
H=40
STATION=8.
DETECTOR=.020
READ=T+.05
AMPLITUDES=(0.,1e-6,1e-5,3e-5,1e-4)
NODES=tuple(gauss(96))
P8=primitive(STATION)


def step(z):
    return moments(z)[0]


def quad(f,a,b):
    return (b-a)*fsum(w*f(a+(b-a)*u) for u,w in NODES)


def inward(x):
    s=step((x-.6)/.2)
    return 1+(1-s)*x+s/sqrt(x)


def linear_segment(a,b,initial,f,n):
    result=[(a,initial)]
    for j in range(n):
        p,u=result[-1]
        q=a+(b-a)*(j+1)/n
        result.append((q,flow(lambda w,z:(f(w,z),),p,q,(u,),1)[0]))
    return result


def central():
    # Compute the launch epoch by tracking the zero-amplitude ray backwards.
    late=linear_segment(READ,T+DELTA,DETECTOR,
           lambda t,x:-exp(-H*DELTA*moments((t-T-DELTA)/DELTA)[1]),300)
    switch=linear_segment(T+DELTA,T,late[-1][1],
           lambda t,x:-1-(1-step((t-T)/DELTA))*x,200)
    xT=switch[-1][1]
    t06=T-log(1.6/(1+xT))
    t08=t06-quad(lambda x:1/inward(x),.6,.8)
    vc=t08+primitive(.8)-P8
    exterior=[(vc+P8-primitive(j/100),j/100) for j in range(800,79,-1)]
    plateau=[(t06-quad(lambda x:1/inward(x),.6,j/1000),j/1000) for j in range(799,600,-1)]
    inner=[(T-log((1+x)/(1+xT)),x) for x in (.6-j*(.6-xT)/150 for j in range(150))]
    full=exterior+plateau+inner+switch[::-1]+late[-2::-1]
    assert all(t<u and x>y for (t,x),(u,y) in zip(full,full[1:]))
    return vc,xT,t06,t08,full


@lru_cache(maxsize=4096)
def fraction(z):
    # Fraction of scalar energy arriving before phase z. f'^2 is symmetric.
    if z<=0:
        return 0.
    if z>=1:
        return 1.
    if z>.5:
        return 1-fraction(1-z)
    if z==.5:
        return .5
    return 4*pi/(ETA*C)*quad(lambda x:shape(x)[1]**2,0,z)


def dust_characteristic(y,t):
    s,q=moments((y-.5)/.3)
    d=.65+.3*q
    D=d**1.5
    z=(1-1.5*t/D)**(1/3)
    return y*z*z, z*z+1.5*y*t*sqrt(d)*s/(D*D*z)


def horizon(vc,mass):
    # x_H versus v through the pulse, backwards from the final radius.
    final=1+2*mass
    layer=linear_segment(1.,0.,final,lambda z,x:.5*ETA*(1-(1+2*mass*fraction(z))/x),200)
    hit=[(vc+(z-.5)*ETA+P8-primitive(x),x) for z,x in layer]
    cross,xcross=hit[len(hit)//2]
    start,r=hit[-1]
    # The vacuum PG ray satisfies dt/dx=1/(1−1/√x).
    # Use a regular variable q=log((√x−1)/(√r−1)) for the small excess.
    a=(r-1)/(sqrt(r)+1)
    def vacuum(t):
        q=(t-start)/(2*(1+a)**2)
        for _ in range(5):
            z=a*exp(q)
            q-=(2*q+4*(z-a)+(z*z-a*a)-(t-start))/(2*(1+z)**2)
        return (1+a*exp(q))**2
    lo,hi=-.3,0.
    for _ in range(55):
        m=(lo+hi)/2
        if (.8**1.5-1.5*m)**(2/3)>vacuum(m):
            lo=m
        else:
            hi=m
    surface=(lo+hi)/2
    xs=vacuum(surface)
    vac=[(t,vacuum(t)) for t in (start+(surface-start)*j/120 for j in range(1,120))]
    # In comoving dust coordinates dt/dy=∂x/∂y on the outgoing ray.
    outer=linear_segment(.8,.5,surface,lambda y,t:dust_characteristic(y,t)[1],360)
    cbrt=(D0-1.5*outer[-1][1])**(1/3)
    def core(y):
        return (D0-(cbrt+(.5-y)/1.3)**3)/1.5
    inside=outer+[(j/200,core(j/200)) for j in range(99,-1,-1)]
    dust=[(t,dust_characteristic(y,t)[0]) for y,t in inside]
    path=([(READ,final)]+hit+vac+dust)[::-1]
    assert all(t<u for (t,x),(u,y) in zip(path,path[1:]))
    return core(0.),surface,xs,cross,xcross,path


def write(name,columns,rows):
    with (DATA/(name+'.csv')).open('w',newline='') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(columns.split())
        w.writerows(rows)


def run():
    vc,xT,t06,t08,ray=central()
    rows=[]
    paths=[]
    for A in AMPLITUDES:
        mass=C*A*A
        origin,surface,xsurface,cross,xcross,h=horizon(vc,mass)
        rows.append((A,mass,1+2*mass,vc-ETA/2,origin,surface,xsurface,cross,xcross,xT,t06,t08))
        paths.extend((A,'horizon',t,x) for t,x in h)
        paths.extend((A,'in',t,x) for t,x in ray if not A or x>=.9)
    write('relay','A mass final v0 origin surface xsurface cross xcross xT t06 t08',rows)
    write('relay-track','A kind t x',paths)
    print(len(rows),'cases,',len(paths),'samples')


if __name__=='__main__':
    run()
