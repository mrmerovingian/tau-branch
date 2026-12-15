"""Checks only selected identities and the limiting Goursat problem of coefficient-draft.ru.md."""
import math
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


def G(x):
    # Complete elliptic integral with negative parameter, via arithmetic-geometric mean.
    a, b = np.ones_like(x), np.sqrt(1+x)
    for _ in range(12):
        a,b = .5*(a+b),np.sqrt(a*b)
    return 1/a


def gauss(f,a,b,n=150):
    x,wt=leggauss(n)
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


def table():
    path=Path(__file__).with_name('coefficient-check.csv')
    with path.open('w',newline='') as f:
        out=csv.writer(f,lineterminator='\n')
        out.writerow(('rho','constant_profiles','vary_c','vary_c_w','candidate_M1'))
        for rho in (.5,.3,.1,.01):
            row=constants(rho)
            assert all(v>u for u,v in zip(row,row[1:]))
            print(rho, *[round(float(v),6) for v in row])
            out.writerow([rho,*[format(x,'.14g') for x in row]])
    a,rho=.560335,.5
    D=.75
    left=gauss(lambda z:G(z*(D-a)/(rho**2*(1-a+z)))**4,0,a)
    right=gauss(lambda z:G(z*(D-z)/rho**2)**4,a,D)+4*.51**2-1
    val=math.sqrt(math.sqrt(left)+math.sqrt(right))/rho
    assert abs(val-2.104880)<1e-6


if __name__=='__main__':
    algebra()
    limiting_wave()
    table()
