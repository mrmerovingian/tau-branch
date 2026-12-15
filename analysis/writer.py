"""Background null labels of the visible initial pulse. No finite-A evolution here."""
from math import cos, sin, sqrt, acosh
if __package__:
    from . import parent as p, access
else:
    import parent as p
    import access

XI=1.18
HSTEP=p.ELL/8
RH=1.065
MID=1.073


def calculate(n=20000):
    table,(end,Hinf)=p.solve(n)
    ri,hi=table[0][1][:2]
    rb=sin(1.2)/ri
    e=ri**2+hi**2
    base=.01*ri**6
    def rhs(y,d):
        u,v,dp=p.profile(y)
        r=rb*y
        gamma=sqrt(1-d[0]/r+(r*hi*u)**2)
        return rb*r*r*(base*u*u+(3*e-base)*v+.5*(dp*gamma/rb)**2),rb/gamma
    c=(rb**3*e,0.)
    for j in range(4000):
        c=p.advance(rhs,1+j/200000,c,1/200000)
    mass,xe=c
    L=10*mass
    re=1.02*rb
    def dist(r):
        return sqrt(r*(r-mass))+mass*acosh(sqrt(r/mass))
    def x(r):
        return xe+dist(r)-dist(re)
    def radius(b):
        lo,hi=re,1.08
        assert x(lo)<b<x(hi)
        for _ in range(50):
            mid=(lo+hi)/2
            if x(mid)<b:lo=mid
            else:hi=mid
        return (lo+hi)/2
    def start(r):
        return access.at_five(*access.start('smooth',r/L))
    B=access.critical(start(RH))
    ai=(XI-1.2)/ri
    bi=x(MID)
    tp=(bi-ai)/2
    print('T, L, B, t_p, x_e, x_h',end,L,B,tp,xe,x(RH))
    traces=[]
    for j in range(97):
        v=XI+(j/32-1)*p.ELL
        a=(v-1.2)/ri
        b=a+2*tp
        r=radius(b)
        y5=start(r)
        gap=access.through(y5,B)-B
        cross=(x(RH)-a)/2
        traces.append([j,v,a,b,(a+b)/2,tp,cross, x(RH)-cross,r,y5,gap,B,L,xe,x(RH),x(1.08),(1.175-1.2)/ri])
    for r in [1.062,1.063,RH,1.068,1.073]:
        print('outgoing',r,'gap',access.through(start(r),B)-B)
    rays=[]
    def sample(eta,r,H):
        xi=XI-HSTEP-(eta-p.T0)
        rays.append([eta,r,H,xi,sin(xi)/r,H*sin(xi)-r*cos(xi),H*sin(xi)+r*cos(xi)])
    for eta,u,_ in table:
        sample(eta,u[0],u[1]-p.C(eta)*u[0])
    r,h=table[-1][1][:2]
    t=table[-1][0]
    def final(y,u):
        return -u[1],u[0]*(1-.01*u[0]**4)
    for k in range(1,76):
        nxt=min(.7+.001*k,end-HSTEP)
        while t<nxt-1.e-12:
            dt=min(1/n,nxt-t)
            r,h=p.advance(final,t,(r,h),dt)
            t+=dt
        sample(nxt,r,h)
        if nxt>=end-HSTEP:break
    print('first, last',traces[0],traces[-1],len(rays),rays[-1])
    return traces,rays


if __name__=='__main__':
    traces,rays=calculate()
    p.write('writer','j v a b x t crossT crossX outside y5 gap B L xe xh xr xl',traces)
    p.write('writer-ray','eta r H xi R minus plus',rays)
