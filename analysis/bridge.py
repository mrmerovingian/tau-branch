"""Einstein--massive scalar collar. All coordinates in units of its initial radius."""
import csv
from pathlib import Path
from math import sqrt,exp,log
from transit import save


ROOT=Path(__file__).resolve().parents[1]
D=.02
CAP=4.
WIDTH=.5
END=1.e-4


def scaled(z,k,h):
    return tuple(a+h*b for a,b in zip(z,k))


def rk(f,t,z,h):
    a=f(t,z)
    b=f(t+h/2,scaled(z,a,h/2))
    c=f(t+h/2,scaled(z,b,h/2))
    d=f(t+h,scaled(z,c,h))
    return tuple(x+h*(p+2*q+2*r+s)/6 for x,p,q,r,s in zip(z,a,b,c,d))


def step(t):
    if t<=0:return 0.
    if t>=1:return 1.
    if t<.001:return 0.
    if t>.999:return 1.
    a,b=exp(-1/t),exp(-1/(1-t))
    return a/(a+b)


def transition(radius,n,output=None):
    k=D**2-radius**2
    def rhs(y,z):
        x,g=z
        f=1-step(y/WIDTH)
        return g,(1-f*f)*(1+3*k*x*x-g*g)/(2*x)
    z=(1.,0.)
    for i in range(n+1):
        y=i*WIDTH/n
        x,g=z
        if output is not None:
            b=1-step(y/WIDTH)
            energy=b*b*(1+3*k*x*x-g*g)/(x*x)
            output.append(dict(y=y,x=x,gamma=g,pi_scale=sqrt(2*energy),
                               mass=x*(1+k*x*x-g*g)/2,exp_plus=2*(D+g/x),
                               exp_minus=2*(D-g/x)))
        if i!=n:z=rk(rhs,y,z,WIDTH/n)
    return x*(1+k*x*x-g*g)/2,x,g


def fit(m,n):
    # The IVT bracket is [M,2M]. The small parameter makes fixed point iteration fast.
    r=2*m
    for _ in range(8):
        mu,_,_=transition(r,n)
        new=m/mu
        if abs(new-r)<2.e-15*r:
            r=new
            break
        r=new
    mu,x,g=transition(r,n)
    assert m<r<2*m and abs((mu*r-m)/m)<1.e-13
    return r,x,g


def initial(r,sign=1):
    # x, V, a, B=a' x^2, phi, p=a x^2 phi', radial null distance.
    return 1.,sign*D,1.,sign*D,0.,sign*sqrt(2*(1+3*D**2-3*r*r)),0.


def rates(r,z):
    x,v,a,B,f,p,l=z
    w=p/(a*x*x)
    return (v,-(1+v*v)/(2*x)+x*(r*r*(3+f*f)-.5*w*w)/2,
            B/(x*x),r*r*(3+f*f)*a*x*x,w,-2*r*r*a*x*x*f,1/a)


def constraint(r,z):
    x,v,a,B,f,p,l=z
    first=1+v*v+2*v*B/(x*a)
    second=(r*r*(3+f*f)+.5*(p/(a*x*x))**2)*x*x
    return abs(first-second)/(1+abs(first)+abs(second))


def row(r,t,z):
    x,v,a,B,f,p,l=z
    return dict(tau=t,x=x,v=v,a=a,phi=f,pi_scale=p/(a*x*x),theta=2*v/x,
                Z=x*(v*v-(r*x*f)**2/3),reach=l,angular=(1+v*v)/(x*x),
                residual=constraint(r,z))


def core(r,n,sign=1,profile=None):
    z=initial(r,sign)
    peak=constraint(r,z)
    turn=0.
    t=0.
    # Evolve in time through V=0, then use log of the decreasing radius.
    if profile is not None:profile.append(row(r,t,z))
    h=.05/n
    for j in range(n):
        f=lambda t,z:rates(r,z)
        new=rk(f,t,z,h)
        if z[1]>0>=new[1]:
            lo,hi=0.,h
            for _ in range(45):
                c=(lo+hi)/2
                if rk(f,t,z,c)[1]>0:lo=c
                else:hi=c
            turn=t+(lo+hi)/2
        z=new
        t=(j+1)*h
        peak=max(peak,constraint(r,z))
        if profile is not None and (j+1)%(n//50)==0:profile.append(row(r,t,z))
    assert z[1]<0 and row(r,t,z)['Z']>0
    angle=z[0]
    # q*(q+.04)=log(angle/x). Cluster steps near the turn before V grows.
    def rhs(q,w):
        t,v,a,B,f,p,l=w
        x=angle*exp(-q*(q+.04))
        dt=-(2*q+.04)*x/v
        return (dt,)+tuple(dt*u for u in rates(r,(x,v,a,B,f,p,l))[1:])
    w=(t,)+z[1:]
    q0=0.
    for i in range(1,9):
        dest=sqrt(log(angle/(10**(-i/2)))+.0004)-.02
        h=(dest-q0)/n
        for j in range(n):
            q=q0+h*j
            w=rk(rhs,q,w,h)
            t=w[0]
            z=(angle*exp(-(q+h)*(q+h+.04)),)+w[1:]
            peak=max(peak,constraint(r,z))
            if profile is not None and (j+1)%(n//25)==0:profile.append(row(r,t,z))
        q0=dest
    assert abs(z[0]-END)<1e-15
    return dict(turn=turn,cutoff_time=t,null_distance=z[-1],velocity=z[1],
                scale=z[2],field=z[4],max_constraint=peak)


def rows():
    with (ROOT/'data/bridge-constraints.csv').open() as f:
        return [{k:float(v) for k,v in p.items()} for p in csv.DictReader(f)]


def generate():
    states=[];collar=[];diagnostics=[]
    for item in rows():
        eps,m=item['eps'],item['mass']
        r,x,g=fit(m,800)
        cutoff=[]
        mu,_,_=transition(r,200,cutoff)
        collar.extend(dict(eps=eps,**p) for p in cutoff)
        profile=[]
        future=core(r,2000,profile=profile)
        past=core(r,2000,-1)
        states.extend(dict(eps=eps,**p) for p in profile)
        coarse=core(r,1000)
        diagnostics.append(dict(eps=eps,mass=m,r0=r,r0_over_M=r/m,edge=x,gamma=g,
                   F=g*g-D*D*x*x,match=abs(mu*r/m-1),**future,
                   earlier_time=past['cutoff_time'],earlier_distance=past['null_distance'],
                   diff=abs(future['cutoff_time']-coarse['cutoff_time']),
                   turn_physical=r*future['turn'],cutoff_physical=r*future['cutoff_time']))
        print(eps,diagnostics[-1],flush=True)
    for name,data in [('bridge-core',states),('bridge-layer',collar),('bridge',diagnostics)]:
        save(name+'.csv',data)


if __name__=='__main__':generate()
