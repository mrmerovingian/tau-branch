"""Reproduce the coefficients, limiting wave experiment, and selected symbolic checks."""
import math
from functools import lru_cache
from pathlib import Path
import csv

import numpy as np
import sympy as sy
from numpy.polynomial.legendre import leggauss


def algebra():
    a, b, r, p, q = sy.symbols('a b r p q', positive=True)
    R = r+a+b
    x = (p-a)*(q-b)/(R*(r+p+q))
    assert sy.factor(x.diff(a)*x.diff(b)-x*(1+x)/R**2)==0
    assert sy.factor(x.diff(a,b)-(1+2*x)/R**2)==0
    y, j = sy.symbols('y j', positive=True)
    f = (1+y*j)**(-sy.Rational(1,2))
    lhs = 4*(y*(1+y)*f.diff(y,2)+(1+2*y)*f.diff(y)+f/4)
    rhs = (1-2*j)*f**3-3*y*j*(1-j)*f**5
    assert sy.factor(lhs-rhs)==0
    # Sign in Y'=rB'+r'B (eq. 6).
    A,B,L,J,om,H,F = sy.symbols('A B L J om H F', positive=True)
    dr = (L*A+J*B)/2
    db = -H*J*B+L*(om**2-A*B)/(2*r)-F**2/(r*J)
    assert sy.expand(r*db+B*dr+H*J*r*B-L*om**2/2-J*B**2/2+F**2/J)==0


    # Weighted sign inequality, valid for general initial data in section 14.
    gamma, v, density, flux, m, hr = sy.symbols("gamma v density flux m hr")
    for sign in (-1, 1):
        w = gamma + sign*v
        deriv = (2*r*gamma*w + m + r**2*hr*v-r**3*density/2
                 + sign*r**2*(hr*gamma-r*flux/2))
        for trace in (0, 1):
            h = hr+2*trace*v/r
            assert sy.expand(deriv - m - 2*r*(gamma-sign*trace*v)*w
                             - sign*r**2*h*w + r**3*(density+sign*flux)/2) == 0
    D, H0, beta, z = sy.symbols("D H beta z", positive=True)
    root = H0-D/beta**2
    F = D+H0+beta*z+2*sy.sqrt(D*(H0-z))
    assert sy.simplify(F.diff(z).subs(z,root)) == 0
    assert sy.simplify(F.subs(z,root)-D*(1+1/beta)-(1+beta)*H0)==0


def G(x):
    # Complete elliptic integral with negative parameter, via arithmetic-geometric mean.
    a, b = np.ones_like(x), np.sqrt(1+x)
    for _ in range(12):
        a,b = .5*(a+b),np.sqrt(a*b)
    return 1/a


@lru_cache(None)
def quadrature(n):
    return leggauss(n)


def gauss(f,a,b,n=150):
    x,wt=quadrature(n)
    return (b-a)/2*np.dot(f(a+.5*(b-a)*(1+x)),wt)


def limiting_wave():
    # Smooth nonconstant alpha, w and c. Rectangular integration of the limiting
    # PDE, compared with the Riemann integral. R >= rho².
    end, rho = 2., .5
    Q = lambda z:.35*(end-z)+.075*(end*end-z*z)/end
    source = lambda z:np.sqrt(2)*(1+z/end)*(1+.1*np.cos(z))
    def exact(z,y):
        integrand = lambda u:source(u)*G((u-z)*(Q(u)-Q(y))/((rho**2+z+Q(y))*(rho**2+u+Q(u))))
        return gauss(integrand,z,y)
    target = np.array([exact(0,end),exact(.25,1.5),exact(.5,1.)])
    errors=[]
    for n in (128,256,512,1024):
        t=np.linspace(0,end,n+1)
        h=end/n
        Z=np.zeros((n+1,n+1))
        i=np.arange(n)
        Z[i,i+1]=h*source(t[:-1]+h/2)
        for width in range(2,n+1):
            i=np.arange(n-width+1)
            j=i+width
            z,y=t[i]+h/2,t[j]-h/2
            k=h*h*(.35+.15*y/end)/(16*(rho*rho+z+Q(y))**2)
            Z[i,j]=((1-k)*(Z[i+1,j]+Z[i,j-1])-(1+k)*Z[i+1,j-1])/(1+k)
        got=np.array([Z[0,n],Z[n//8,3*n//4],Z[n//4,n//2]])
        errors.append(np.max(abs(got-target)))
    print("PDE maximum errors at three points",list(map(float,errors)))
    assert min(np.array(errors[:-1])/errors[1:])>3.8 and errors[-1]<2e-5


def constants(rho):
    D=1-rho*rho
    # z = D cos(theta) avoids extremely narrow end layers at small rho.
    def moment(k):
        f=lambda t:np.sin(t)*G((D*np.sin(t)/(2*rho))**2)**k
        return 2*D*gauss(f,0,math.pi/2,320)
    assert abs(moment(1)-4*rho*math.log(1/rho))<1e-12
    return [moment(1)/(rho*(2*D)**.75),moment(2)**.5/(rho*(2*D)**.25),
            moment(4)**.25/rho,math.sqrt(math.sqrt(D)+math.sqrt(3))/rho]


def left_right(rho, mass, a, n=192):
    t = rho*rho
    D = 1-t
    L = gauss(lambda z:G(z*(D-a)/(t*(1-a+z)))**4,0,a,n)
    R = gauss(lambda z:G(z*(D-z)/t)**4,a,D,n)+4*mass**2-1
    return L, R


def optimize(rho, mass, n=192):
    D, H = 1-rho*rho, 4*mass*mass-1
    beta = 2*(1-rho)**4-1
    I = max(0,H-D/beta**2) if beta>0 else 0
    if H>=D:
        B=(math.sqrt(D)+math.sqrt(H-I))**2+2*(1-rho)**4*I
        return D,I,B**.25/rho
    def value(a):
        L,R=left_right(rho,mass,a,n)
        return math.sqrt(math.sqrt(L)+math.sqrt(R))/rho
    lo,hi=0.,D
    for _ in range(54):
        x,y=(2*lo+hi)/3,(lo+2*hi)/3
        if value(x)<value(y):
            lo=x
        else:
            hi=y
    a=(lo+hi)/2
    if value(D)>=value(a)-1e-14:
        a=D
    return a,0.,value(a)


def table():
    path=Path(__file__).resolve().parents[1]/'data'/'coefficient.csv'
    with path.open('w',newline='') as f:
        out=csv.writer(f,lineterminator='\n')
        out.writerow(('rho','M','constant_profiles','vary_c','vary_c_w','simple_bound','a','I','family'))
        for rho,mass in ((.5,1.),(.3,1.),(.1,1.),(.01,1.),(.5,.51),(.5,.55),(.75,.51)):
            row=constants(rho)
            row[-1]=math.sqrt(math.sqrt(1-rho**2)+math.sqrt(4*mass**2-1))/rho
            a,I,val=optimize(rho,mass)
            assert row[0]<row[1]<row[2] and val>=max(row)-1e-12
            if mass==.51 and rho==.5:
                assert abs(val-2.104880)<5e-7 and abs(a-.56033610717221156)<1e-7
            if mass==1 and rho==.01:
                assert abs(val-167.379567)<5e-7 and abs(I-1.821699)<5e-7
            assert abs(optimize(rho,mass,96)[2]-val)<2e-11
            print(rho,mass,*[round(float(v),6) for v in [*row,a,I,val]])
            out.writerow([rho,mass,*[format(x,'.11g') for x in row],format(a,'.6f'),format(I,'.11g'),format(val,'.11g')])


if __name__=='__main__':
    algebra()
    limiting_wave()
    table()
