"""Independent variables, exact symbolic identities and published numeric tables."""
import json
from math import exp, log, sqrt, pi
from pathlib import Path
import sys
import numpy as np
import sympy as s

root=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(root/'analysis'))
from nariai import evolution, VSHIFT, R0, RADII, SCALES

r,C,U,a,D,x,m=s.symbols('r C U a D x m',positive=True)
def zero(expr):
    assert s.simplify(expr)==0,expr
def derivative(expr):
    return sum(s.diff(expr,y)*dy for y,dy in (
        (r,-U/r),(U,a**2*(1-r**2)),(a,-C*a/r**2),(C,-a**2*r**2)))
def dz(expr):
    return r**2*derivative(expr)/C
constraint=U**2+2*C*U-D*(1-D)+a*a*r*r*(1-r*r)
zero(derivative(constraint))
W=C*C-a*a*r**4
zero(derivative(W)-4*a*a*r*r*U)
y=a*a*(1-r*r)/D
zero(dz(W/D)-2*r*r*(dz(y)+2*y))
zero(1-x**2-(1-2*x**3/(3*r)-r**2/3)-(r-x)**2*(r+2*x)/(3*r))
zero(s.integrate(x*x/s.sqrt(1-x*x),(x,0,1))-s.pi/4)
Y=s.sqrt(1+x*x)*s.asinh(x)/x**3-x**-2
zero(x*Y.diff(x)+2*Y-(1-Y)/(1+x*x))
A=(s.log(x)+x**-2-(1+x*x)**s.Rational(3,2)*s.asinh(x)/x**3)/3
zero(A.diff(x)*x-Y)
k=s.Rational(2,3)
I=s.limit(A,x,s.oo)-s.limit(A-s.log(x/s.sqrt(k))/3,x,0,dir='+')
zero(-2+4*(s.Rational(2,9)+I)-k*(1-s.log(4*k)))
zero(-3*I+s.Rational(1,3)-s.log(2*s.sqrt(k))+1)
print('PASS constraints, energy infimum, transition profile and constants')


def conformal(L,N):
    """Independent initial value problem in t=log(1+eta). Uses the evolution equations for U and W."""
    D=exp(-L)
    R=sqrt(1-D)
    def f(t,state):
        # v=a(1+eta), V=W/D, w=(1-r^2)/[D(1+eta)^2], p=U/[D(1+eta)]
        logv,V,w,p,phi=state
        v=exp(logv)
        r2=1-D*exp(2*t)*w
        c=sqrt(D*exp(2*t)*V+v*v*r2*r2)
        return np.array([1-c/r2,4*v*v*r2*p,2*(p-w),v*v*w-p,sqrt(2)*R*exp(t-L/2)/r2])
    def rk(t,z,h):
        f0=f(t,z)
        f1=f(t+h/2,z+h/2*f0)
        f2=f(t+h/2,z+h/2*f1)
        f3=f(t+h,z+h*f2)
        return z+h*(f0+2*f1+2*f2+f3)/6
    def square(t,z):
        return 1-D*exp(2*t)*z[2]
    t=0.
    state=np.array([0.,0.,1.,0.,0.])
    step=1/N
    for r in (R0,*RADII):
        while square(t+step,rk(t,state,step))>r*r:
            state=rk(t,state,step)
            t+=step
            assert t<L
        lo,hi=0.,step
        for _ in range(45):
            h=(lo+hi)/2
            if square(t+h,rk(t,state,h))>r*r:
                lo=h
            else:
                hi=h
        state=rk(t,state,h)
        t+=h
        logv,V,w,p,phi=state
        v=exp(logv)
        U=D*exp(t)*p
        a=v*exp(-t)
        C=sqrt(D*V+a*a*r**4)
        assert abs(U**2+2*C*U-D*R**2+a*a*r*r*(1-r*r))<D*1e-6
        if r==R0:
            phi0=phi
            continue
        j=U/(a*r)
        P=sqrt(2*D)*R/(a*r*r)
        parallel=P**2/2-(j*j+1)/(r*r)
        perp=(j*j+1-r*r)/(2*r*r)+P*P/4
        assert parallel>perp>0
        yield [phi-phi0,log(parallel),-L+log(exp(t)-1)]

data=np.loadtxt(root/'data/nariai-critical.csv',delimiter=',',skiprows=1)
values=data.reshape(len(SCALES),3,len(RADII),15)
assert np.isfinite(data).all()
fine=values[:,2]
expected=json.loads((root/'assets/nariai-data.js').read_text().split('=',1)[1].rstrip(';\n'))
np.testing.assert_array_equal(fine.reshape(-1,15),expected)
errors=[]
for i,L in enumerate(SCALES[:3]):
    ref=np.array(list(conformal(L,2048)))
    errors.append(abs(fine[i][:,[5,6,11]]-ref).max())
print('Independent conformal integration, max absolute errors',errors)
assert max(errors)<1.4e-11
grid=abs(fine-values[:,1])
assert grid[:,:,5].max()<1e-9 and grid[:,:,6].max()<1e-7
assert abs(fine[-1,:,3]-VSHIFT).max()<.00012
assert abs(fine[-1,:,7]-fine[-1,:,8]).max()<.00006
assert abs(fine[-1,:,12]-fine[-1,:,13]).max()<.00005
assert abs(fine[-1,:,14]+log(2*sqrt(2/3))-1).max()<.0001
for L in (128,1024,65536):
    ref=np.array(evolution(L,128,span=40))
    assert abs(ref-fine[SCALES.index(L)]).max()<1e-6
print('PASS three grids, two window lengths, archived data and limits')
