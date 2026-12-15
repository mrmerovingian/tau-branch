"""Pointwise substitution test for raycone.cpp, not a convergence proof.

Uses the unexpanded cubic field equation, Raychaudhuri equation, Einstein
constraints and scalar commutators. Requires a C++17 compiler.
"""
import csv
from decimal import Decimal as D, localcontext
from math import isclose, sin, tan
import os
from pathlib import Path
import subprocess
import tempfile


ROOT=Path(__file__).resolve().parents[1]
DRIVER=r'''
#include <iostream>
#include <iomanip>
#define main raycone_entry
#include "raycone.cpp"
#undef main
int main(){
    std::cout<<std::setprecision(17);
    double eta,r,B,w;
    while(std::cin>>eta>>r>>B>>w){
        Background b(eta,Ref{r,B});
        State a={},d={}; Flux f{}; Info q{};
        for(auto& x:a)std::cin>>x;
        local<true>(b,w,a,d,f,q);
        for(double x:d)std::cout<<x<<' ';
        for(double x:{f.j,f.p,f.out,q.D,q.nr,q.nt,q.speed,q.tilt,q.accel,q.minus,q.plus,
                      q.Y,q.inv,q.matter,q.rho,q.flux,b.vel.r,b.vel.B,b.h,b.hp,b.g,b.gp,b.gpp,
                      b.n,b.d,b.dp,b.k1,b.k2})std::cout<<x<<' ';
        std::cout<<'\n';
    }
}
'''


def step(s):
    if s<=0 or s>=1:
        return D(int(s>=1)),D(0),D(0)
    a,b=1/s,1/(1-s)
    f=1/(1+(a-b).exp())
    fp=f*(1-f)*(a*a+b*b)
    return f,fp,fp*(1-2*f)*(a*a+b*b)+2*f*(1-f)*(b**3-a**3)


def gate(y,points):
    a,b,c,d=map(D,points.split())
    t,length=(a,b-a) if abs(y)<c else (d,c-d)
    f,p,q=step((abs(y)-t)/length)
    return f,p*(1 if y>=0 else -1)/length,q/length**2


def expected(case):
    y,r,B,w0,z,J,p,T,W,R,K,inc,out,chi=map(lambda x:D(str(x)),case)
    c,cy,cyy=gate(y,'.04 .06 .12 .14' if y<0 else '.23 .27 .52 .56')
    c,cy,cyy=[s*D('1.1' if y<0 else '-3.5') for s in (c,cy,cyy)]
    step0,step1,_=gate(y,'.02 .035 .15 .17' if y<0 else '.20 .22 .57 .59')
    # Differentiate with respect to eta first, then convert to proper time.
    ry=c*r-B
    By=(1-r**4/100)*r-c*B
    ryy=cy*r+c*ry-By
    Byy=(1-r**4/20)*ry-cy*B-c*By
    ryyy=cyy*r+2*cy*ry+c*ryy-Byy
    h=-ry
    hp=-r*ryy
    hpp=-r*(ry*ryy+r*ryyy)
    g=2*(h-B)
    gp=2*(hp-r*By)
    gpp=2*(hpp-r*(ry*By+r*Byy))
    n=r**6/50
    d=n*(1+step0/100)
    dp=6*ry*d+r*n*step1/100
    k0=-2*hp-3*h*h-r*r
    k1=-2*hp+2*r*r-3*h*g
    k2=d-k1+gp-6*h*g-3*g*g/2
    k0p=-2*hpp-6*h*hp-2*r*r*ry
    k1p=-2*hpp+4*r*r*ry-3*(hp*g+h*gp)
    k2p=dp-k1p+gpp-6*(hp*g+h*gp)-3*g*gp
    v=1+z
    X=v*v/2
    a=X-D('.5')
    H=h+J/3
    ht=h+T
    hr=3*H-2*ht
    s=ht-H
    u,q=(inc+out)/2,(inc-out)/2
    F=k0+k1*a+k2*a*a/2
    Fx=k1+k2*a
    Fp=k0p+k1p*a+k2p*a*a/2
    V=Fx-2*gp*a+2*X*gp
    U=Fp-2*X*(k1p+k2p*a)+2*X*gpp*a
    D0=Fx+2*X*k2-2*gp*a-2*X*gp+6*X*X*g*g
    coef=D0+6*g*v*H
    rho0=2*X*(Fx-gp*a)-F
    rho=rho0+3*g*H*v**3
    pressure=F-2*X*gp*a
    ric0=(rho+3*pressure)/2+u*u
    A=(U-3*H*v*V+g*(2*X*(ric0+6*s*s-6*H*H)-2*p*p))/coef
    ric=ric0-3*g*X*A
    pr=pressure-2*g*X*A+(u*u+q*q)/2
    rho+=(u*u+q*q)/2
    ne=u*q-2*g*X*p
    alpha=-p/v
    w=w0+W
    r2=(r*r+w0*w0)*(-2*R).exp()
    # Momentum and Hamiltonian constraints, no spatial differencing.
    eHt=(hr-ht)*w-ne/2
    ew=(r2-3*w*w+2*hr*ht+ht*ht-rho)/2
    nHt=(w*w-r2-3*ht*ht-pr)/2+alpha*w
    nw=eHt+alpha*ht-hr*w
    # Here e(alpha) is in the separately tested J flux.
    nTr=-hr*hr-2*ht*ht-ric+alpha*alpha+2*alpha*w
    nu=(2*w+alpha)*q-3*H*u
    nq=alpha*u-hr*q
    sources=[A-p,nTr-3*v*hp,alpha*A-hr*p,nHt-eHt-v*hp,
             nw-ew-v*(r*r+w0*w0-h*w0),ht-w-v*(h-w0),
             alpha-hr+v*h,nu+nq,nu-nq,u-q]
    flux=[J-alpha,p-A,2*(u-q)]
    N=V+4*g*H*v-2*X*X*g*g+2*g*A
    tilt=2*g*p/coef
    nr=(N+4*g*v*s)/coef+tilt*tilt
    nt=(N-2*g*v*s)/coef
    Y=coef+6*g*v*s
    # Remove the entire explicit expansion, shear and gradient dependence.
    margin=D0*(V-2*X*X*g*g)-D0**2/3+2*g*U+2*g*g*v*v*((rho0+3*pressure)/2+u*u)
    assert abs(margin-(coef**2*nr-Y**2/3))<D('1e-42')
    symbol=[coef,nr,nt,max(nr,D(0)).sqrt()+abs(tilt),tilt,A,ht-w,ht+w,Y,
            margin,u,rho-3*(r*r+h*h),ne]
    return [x/(r*v) for x in sources]+flux+symbol+[ry,By,h,hp,g,gp,gpp,n,d,dp,k1,k2]


def probes():
    with (ROOT/'data/parent.csv').open(encoding='ascii') as f:
        for row in csv.DictReader(f):
            t,r,B=map(float,(row['eta'],row['r'],row['Theta']))
            if not -.2<=t<=.6:
                continue
            a=r/tan(1.18-1/1024-(t+.2))
            u=.0002*sin(51*t+.347)
            # Local jets; no claim that the deliberately large probes
            # themselves belong to a hyperbolic spacetime development.
            for v in (.000001,.013):
                yield (t,r,B,a,v*sin(57*t+.1),-.27*v,.19*v,.31*v,-.8*v,.7*v,
                       -.2*v,2*u+.6*v,-.4*u+.3*v,0.)


def main():
    cases=list(probes())
    assert len(cases)==1602
    with tempfile.TemporaryDirectory() as d:
        exe=Path(d)/'probe'
        subprocess.run([os.environ.get('CXX','c++'),'-std=c++17','-O2','-I',str(ROOT/'analysis'),
                        '-x','c++','-','-o',str(exe)],input=DRIVER,text=True,check=True)
        body='\n'.join(' '.join(map(str,c)) for c in cases)+'\n'
        out=subprocess.run([str(exe)],input=body,text=True,check=True,capture_output=True)
    values=out.stdout.splitlines()
    assert len(values)==len(cases)
    with localcontext() as ctx:
        ctx.prec=62
        for row,c in zip(values,cases):
            direct=expected(c)
            check=list(map(float,row.split()))
            assert len(check)==len(direct)==38
            for i,(a,b) in enumerate(zip(direct,check)):
                assert isclose(float(a),b,abs_tol=3e-10,rel_tol=3e-9),(c[0],i,a,b)
    print('Checked 38 components at',len(cases),'local jets from eta=-.20 to +.60.')


if __name__=='__main__':
    main()
