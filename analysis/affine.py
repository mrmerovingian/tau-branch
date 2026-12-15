"""Einstein--massless-scalar equation, Lambda = 1, Supplement 30.
Evolve v derivatives in u and recover primitives by spectral integration.
"""
import csv
import json
import math
from pathlib import Path
import numpy as np
from numpy.polynomial import chebyshev as ch

ROOT=Path(__file__).resolve().parents[1]
SQ=math.sqrt


def profile(t):
    return math.exp(4-1/(t*(1-t))) if 0<t<1 else 0.


nodes,weights=np.polynomial.legendre.leggauss(96)
NORMAL=SQ(sum(w*profile(.5*(t+1))**2 for t,w in zip(nodes,weights))/2)


def horizon(x):
    b=SQ(3/(1+x+x*x))
    a=x*b
    p=b-a
    k=(b*b-1)/(2*b)
    j=(1-a*a)/(2*a)
    return a,b,p,k,j


def limit(x,vstop):
    a,b,p,k,j=horizon(x)
    # c(1,v) in the limiting static block. v is affine on u=0.
    vbar=p/k*math.expm1(-k/j*math.log1p(-j*vstop/p))
    zmax=(b-a)**(k/j)*(2*b+a)**(1-k/j)/k
    def z(r):
        return (r-b)/k*((r-a)/(b-a))**(-k/j)*((r+b+a)/(2*b+a))**(k/j-1)
    def radius(u):
        zgoal=(u-1)*vbar
        if zgoal>=zmax: raise ValueError("Beyond the limiting patch")
        lo,hi=b,2*b
        while z(hi)<zgoal: hi*=2
        for _ in range(56):
            m=(lo+hi)/2
            if z(m)<zgoal: lo=m
            else: hi=m
        return .5*(lo+hi)
    return vbar,zmax,radius


def spectral(n,vstop):
    z=-np.cos(np.arange(n+1)*np.pi/n)
    v=.5*vstop*(1+z)
    to_coeff=np.linalg.inv(ch.chebvander(z,n))
    primitive=ch.chebint(to_coeff,axis=0,lbnd=-1)
    quad=.5*vstop*ch.chebvander(z,n+1)@primitive
    quad[0,:]=0
    diff=2/vstop*ch.chebvander(z,n-1)@ch.chebder(to_coeff,axis=0)
    return v,quad,diff


def params(x,eps):
    A,B,p,k,j=horizon(x)
    a=A*(1-eps)
    p*=1-eps
    d=min((2*eps-eps*eps)/(8*a),(1-a)**2*(2+a)/(12*a*(1+p)))
    return a,p,d,B


def solve(x,eps,n=32,m=192,vstop=.25,end=9,save=False):
    a,p,d,B=params(x,eps)
    v,Q,D=spectral(n,vstop)
    rv=a+d*v
    delta=eps**2
    kick=p+delta**2
    # r0, du r0, phi0, R_v, (r phi)_v, (log(rc))_v
    state=np.r_[a,p,0.,2*rv*d,0*rv,d/rv]
    def evaluate(w):
        r0,s,h=w[:3]
        L,V,W=w[3:].reshape(3,-1)
        R=r0*r0+Q@L
        Z=r0*h+Q@V
        r=np.sqrt(R)
        c=r0*np.exp(Q@W)/r
        phi=Z/r
        pv=(V-.5*Z*L/R)/r
        return R,r,c,phi,pv,L,Z
    def rhs(t,w):
        r0,s,h=w[:3]
        f=profile((t-(1-.75*eps))/(.5*eps))/(NORMAL*SQ(.5*eps))
        phiu=f*SQ(2*kick/r0)
        R,r,c,phi,pv,L,Z=evaluate(w)
        Ruv=c*(R-1)
        Ru=2*r0*s+Q@Ruv
        Zuv=(.5*Ruv/R-.25*Ru*L/R**2)*Z
        pu=(s*h+r0*phiu+Q@Zuv-.5*Z*Ru/R)/r
        Huv=c*(1+R)/(2*R)-pu*pv
        dw=np.empty_like(w)
        dw[:3]=[s,-kick*f*f,phiu]
        dw[3:].reshape(3,-1)[:]=Ruv,Zuv,Huv
        return dw
    def inspect(w):
        r0,s,h=w[:3]
        R,r,c,phi,pv,L,Z=evaluate(w)
        ru=(2*r0*s+Q@(c*(R-1)))/(2*r)
        rv=L/(2*r)
        # Unused Raychaudhuri equation and flux equation for the mass.
        cv=D@(rv/c)+.5*r*pv**2/c
        mass=r/2*(1-R/3+2*ru*rv/c)
        mv=D@mass+R*ru*pv**2/(2*c)
        return (r0,s,rv[0],r[-1],ru[-1],rv[-1],phi[-1],mass[-1],
                max(abs(cv)),max(abs(mv)),Q[-1]@c)
    trace=[]
    def run(lo,hi,count,segments):
        nonlocal state
        h=(hi-lo)/count
        for i in range(count):
            t=lo+i*h
            k=rhs(t,state)
            l=rhs(t+.5*h,state+.5*h*k)
            z=rhs(t+.5*h,state+.5*h*l)
            y=rhs(t+h,state+h*z)
            state+=h/6*(k+2*l+2*z+y)
            if save and (i+1)%(count//segments)==0:
                trace.append((lo+h*(i+1),*inspect(state)))
    if save:trace.append((0.,*inspect(state)))
    run(0.,1-eps,m,32)
    run(1-eps,1.,m,32)
    at_s=inspect(state)
    if end>1:run(1.,end,m*2,128)
    return at_s,inspect(state),trace


def table(key,title,rows):
    with (ROOT/'data'/('affine-'+key+'.csv')).open('w',newline='',encoding='utf-8') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(title.split())
        w.writerows([[format(value,'.15g') for value in row] for row in rows])


def fluxes():
    # Bracket a whole family of smooth near-rectangles. No prescribed threshold
    # for delta is needed; any sufficiently small choice below tau^2 works.
    x=.5
    _,B,pstar,_,_=horizon(x)
    seq=[]
    for k in range(3,21):
        t=2.**(-k)
        p=(1-t*t)*pstar
        low=B*t*t+p*t/2
        high=low+t**5/2
        rmin=(1-t*t)*(B-t*pstar)-t**5
        pmin=2*(1-x)/t
        pmax=2*(p+t**4)/(t*(1-4*t)*rmin)
        b=B-high
        D=(SQ(12-3*b*b)-b)/2
        eta=SQ(high)
        I=((1-(1-x)*eta)**3-x**3)/(3*(1-x))
        bound=2*b*x*I/(D*(1-b*b/(B*B)))*max(0,b-D-(D/x-b)/eta)**2
        seq.append((t,low,high,pmin,pmax,bound,low*pmin,high*pmax,B*(1-x)**2))
    table('flux','tau gap_min gap_max peak_min peak_max J5_min product_min product_max coefficient',seq)
    return seq

def main():
    cases=[]
    summary=[]
    paths=[]
    residuals=[]
    x=.5
    vbar,zinf,rlim=limit(x,.25)
    for k in range(6):
        eps=.08/2**k
        a,p,d,B=params(x,eps)
        for n,m in [(12,64),(20,128),(28,256),(36,512),(44,1024)]:
            s,e,t=solve(x,eps,n,m,save=True)
            residuals.append([eps,n,m,s[0],s[1],s[2],e[3],e[4],e[5],e[8],e[9],
                              max(row[9] for row in t),max(row[10] for row in t)])
        print(eps,s[:3],e[3:6])
        paths.extend([(eps,*row) for row in t])
        summary.append([eps,a,p,d,B,s[0],s[1],s[2],B-s[0],s[-1],e[3],e[4],e[5],
                        rlim(9),vbar,zinf,e[8],e[9]])
        # Round graphical samples, retaining the very small ingoing slope at S.
        cases.append({'eps':eps,'b':s[0],'du':s[1],'dv':s[2],
                      'path':[[row[i] for i in (0,1,4,5,6)] for row in t[64:]]})
    table('evolution','eps u r_axis ru_axis rv_axis r_probe ru_probe rv_probe phi_probe mass_probe focus_defect mass_defect affine_probe',paths)
    table('summary','eps a p d B b ru_S rv_S margin V_S r_probe ru_probe rv_probe limit_probe V_limit z_infty focus_defect mass_defect',summary)
    table('convergence','eps n m b ru_S rv_S r_probe ru_probe rv_probe focus_final mass_final focus_sampled mass_sampled',residuals)
    examples=[]
    for x in [.1,.25,.5,.75,.9,.99,1]:
        for eps in [.04,.01,.0025]:
            a,p,d,B=params(x,eps)
            s=solve(x,eps,n=24,m=512,end=1)[0]
            mass=a/2*(1-a*a/3+2*p*d)
            examples.append([x,eps,a,p,d,mass,B,s[0],s[1],s[2],B-s[0]])
    table('radii','x eps a p d exterior_mass B b ru_S rv_S margin',examples)
    out={'flux':fluxes(),'radii':examples,'cases':cases,'limit':[rlim(1+i/16) for i in range(129)]}
    raw=json.dumps(out,default=float,separators=(',',':'),allow_nan=False)
    (ROOT/'assets/affine-data.js').write_text('window.affine77 = '+raw+';\n')


if __name__=='__main__':
    main()
