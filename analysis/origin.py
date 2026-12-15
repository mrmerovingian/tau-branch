"""Kantowski-Sachs approach to the field variation bound, r0=1, j0=1."""
from math import exp, expm1, log, log1p, ceil, sqrt
import json
from radar import Profile, side, table, ROOT
import numpy as np


def rk4(f,x,y,h):
    def move(k,scale):
        return tuple(v+scale*w for v,w in zip(y,k))
    a=f(x,*y)
    b=f(x+h/2,*move(a,h/2))
    c=f(x+h/2,*move(b,h/2))
    d=f(x+h,*move(c,h))
    return tuple(v+h*(p+2*q+2*r+s)/6 for v,p,q,r,s in zip(y,a,b,c,d))


def turn(n,lam,N):
    # Integrate (19) backwards using z=log(1+n*j), including j=0.
    def f(z,r,U,P,t):
        j=expm1(z)/n
        D=(j*j+1-lam*r*r)/(2*r)+r*P*P/4
        dt=exp(z)/(n*D)
        return -j*dt,(U*U+2*j*U/r-lam)*dt,(2*j/r+U)*P*dt,dt
    z0=log1p(n)
    y=(1.,n*n-1+lam/2,2.*n,0.)
    for i in range(N):
        y=rk4(f,z0*(1-i/N),y,-z0/N)
    R,U,P,t=y
    return [R,-U,-t,abs(P*P/2+lam-1/(R*R))]


def collapse(n,lam,rho,N):
    # (20) with u = log(j). Finite numbers even when j exceeds the float range.
    X1=-log(rho)
    def f(u,X,h,L,t):
        corr=(lam*exp(-2*X)-1)*exp(-2*u)
        dx=1/(.5+h*h-.5*corr)
        return dx,h*corr*dx,2*h*dx,exp(-X-u)*dx
    y=(0.,float(n),0.,0.)
    u=0.
    step=1/N
    while u<32:
        z=rk4(f,u,y,step)
        if z[0]>=X1:
            left,right=0.,step
            for _ in range(46):
                mid=(left+right)/2
                if rk4(f,u,y,mid)[0]<X1:
                    left=mid
                else:
                    right=mid
            y=rk4(f,u,y,mid)
            u+=mid
            break
        y=z
        u+=step
    X,h,L,t=y
    if X<X1:
        # After 32 the correction to d log(h)/du is <= 2 exp(-64).
        u+=(X1-X)*(.5+h*h)
        L+=2*h*(X1-X)
    inv=exp(-2*u)
    tidal=max(abs(.5+h*h+.5*(1-lam*rho*rho)*inv),abs(2*h*h-1-inv))
    logB=2*u+2*X1+log(tidal)  # endpoint, also peak in the sampled family
    return [u,h,L,t,logB,L/sqrt(logB),sqrt(2*X1)]


class Window(Profile):
    width=1.
    def __init__(self,k):
        super().__init__(True,2.**-k)
        self.width=1.

    def radii(self):
        return 1+np.array([1.,1.5,2.])*sqrt(self.a)


def windows(k,N):
    model=Window(k)
    rows=[]
    for z,row in zip((1.,1.5,2.),side(model,N)):
        center,_,ratio,residual,r,sigma=row
        j=model.velocity(center)[0]
        Ru=-r*j*ratio
        rows.append([k,z,N,Ru/model.a,2*z*z-sqrt(z**4+.1),residual/model.a])
    return rows


def main():
    series=[]
    for lam in (0.,.5):
        for n in (4,8,16,32,64,128,256):
            for N in (64,128,256):
                start=turn(n,lam,4*N)
                for rho in (.5,2/3,.9):
                    series.append([lam,rho,n,N,*collapse(n,lam,rho,N),*start])
    checks=[row for k in range(10,25,2) for N in (32,64,128) for row in windows(k,N)]
    table('origin-collapse.csv','lambda rho n N log_J h_end variation proper_time log_peak_tide coefficient limit R_turn H_turn time_to_start constraint_error',series)
    table('origin-rays.csv','exponent z N Ru_over_epsilon limit scaled_flux_error',checks)
    js={'series':[row for row in series if row[3]==256],
        'rays':[row for row in checks if row[2]==128]}
    (ROOT/'assets/origin-data.js').write_text('window.origin58='+json.dumps(js,allow_nan=False,separators=(',',':'))+';\n',encoding='utf-8')
    print(len(series),len(checks),max(row[-1] for row in js['series']))
    print(js['series'][0],js['series'][-1],js['rays'][-3])


if __name__=='__main__':
    main()
