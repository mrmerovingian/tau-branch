"""Finite-energy illumination of infinite duration. See notes/tails.md."""
import math
from transit import K, before, rk, save

M0 = K/2
START = 1.52
SHELL = 1.59
ENERGIES = (1e-5, 1e-4, 1e-3)
# Negative ids encode inverse powers, positive ids encode sigma/g_c.
FAMILIES = (-4, -8, .75, 1., 1.5, 2., 4., 6., 8.)
END = 48


def metric(y,m):
    return 1-2*m/y+K/y**4


def gravity(y,m):
    return 2*K/y**5-m/y**2


def horizon(m):
    a,b = 1., (2*K/m)**(1/3)
    assert metric(a,m)>0>metric(b,m)
    for _ in range(60):
        c=(a+b)/2
        if metric(c,m)>0:
            a=c
        else:
            b=c
    return b,gravity(b,m)


def illumination(k,energy):
    # dm/dx where x=g_c*(v-v_a); both beta densities integrate to energy.
    a=k if k>0 else -k-1
    coefficient=energy*math.prod(a+i for i in range(5))/24
    if k>0:
        return lambda x: coefficient*math.exp(-k*x)*math.expm1(-x)**4
    return lambda x: coefficient*(x/(1+x))**4*(1+x)**k


def solve(k,energy,steps=128,limit=END):
    """Surface Y and separate outgoing shell R in a common incoming geometry."""
    yc,g=horizon(M0+energy)
    y0,_,b0,_,va=before(1.60-START)
    f0=metric(SHELL,M0)
    assert f0<0
    flux=illumination(k,energy)
    def rhs(x,state):
        m,y,logb,gamma,V,R,G,ratio=state
        b=math.exp(logb)
        dm=flux(x)
        return (dm, (metric(y,m)-b*b)/(2*g), -gravity(y,m)/g,
                -dm/(y*b), b/(y*g), metric(R,m)/(2*g),
                gravity(R,m)/g, -2*dm*math.exp(G)/(R*f0))
    state=(M0,y0,math.log(b0),1.,START,SHELL,0.,1.)
    first=None
    history=[]
    residual=0.
    for j in range(limit*steps+1):
        x=j/steps
        m,y,logb,gamma,V,R,G,ratio=state
        b=math.exp(logb)
        L=flux(x)*g
        I=2*L/(b*b*y*y)
        residual=max(residual,abs(metric(y,m)-b*(2*gamma-b)))
        if gamma<=0 and first is None:
            first=x-1/steps+prev/(prev-gamma)/steps
        prev=gamma
        if j%(steps//4)==0:
            history.append(dict(k=k,energy=energy,x=x,v=va+x/g,m=m,radius=y,
                                b=b,Gamma=gamma,V=V,L=L,I=I,R=R,ratio=ratio))
        if j<limit*steps:
            state=rk(rhs,x,state,1/steps)
    result=dict(k=k,energy=energy,yc=yc,g=g,Va=START,va=va,V_end=V,
                gamma_end=gamma,exit_x=first if first is not None else -1.,
                I_end=I,ratio_end=ratio,constraint=residual)
    return result,history


if __name__=='__main__':
    cases=[solve(k,e) for e in ENERGIES for k in FAMILIES]
    for row,_ in cases:
        # Near k=1 the first zero can lie far beyond the displayed interval.
        if row['k']<=1 and row['exit_x']<0:
            extension=solve(row['k'],row['energy'],limit=200)[0]
            assert extension['exit_x']>END
            row['exit_x']=extension['exit_x']
    save('tails.csv',[s for s,_ in cases])
    save('tail-paths.csv',[r for _,h in cases for r in h])
    # Bracket a zero of the limiting normal derivative for two exponents.
    # Keep the bracketing values so that both signs can be checked.
    bounds=[]
    for k,lo,hi in ((1.5,.0009,.001),(2.,.002,.0025)):
        for _ in range(16):
            mid=(lo+hi)/2
            if solve(k,mid,64,80)[0]['gamma_end']>0:
                lo=mid
            else:
                hi=mid
        for energy in (lo,hi):
            value=solve(k,energy,128,96)[0]['gamma_end']
            bounds.append(dict(k=k,energy=energy,gamma=value))
            print(k,energy,value)
        assert bounds[-2]['gamma']>0>bounds[-1]['gamma']
    save('tail-bounds.csv',bounds)
