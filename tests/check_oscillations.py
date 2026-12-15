"""Checks on the annular construction, constraints and radial cap (not a PDE solver)."""
from pathlib import Path
from fractions import Fraction as Q
import csv
import json
import math
import random

import numpy as np
import sympy as sp

ROOT=Path(__file__).resolve().parents[1]


def identities():
    r,u,g,k,L,m,H,P,X=sp.symbols('r u Gamma k Lambda m H Pi X',positive=True)
    D=(P*P+X*X)/2
    current=P*X
    m0=r*(1-g**2+u**2-L*r**2/3)/2
    dG=m/r**2-L*r/3+H*u-r*D/2
    dU=H*g-r*current/2
    dm=sp.diff(m0,r)*g+sp.diff(m0,g)*dG.subs(m,m0)+sp.diff(m0,u)*dU
    assert sp.simplify(dm-r**2*(g*D-u*current)/2)==0
    assert sp.expand(((g+u)*(P-X)**2+(g-u)*(P+X)**2)*r**2/8-dm).simplify()==0
    for sign in [-1,1]:
        assert sp.simplify(dm.subs({u:sign*u,X:-sign*P})-r**2*(g+u)*P**2/2)==0
    f=g**2-u**2
    assert sp.simplify(1/(g+u)-1/(2*g)-f/(2*g*(g+u)**2))==0
    h=sp.symbols('h',positive=True)
    # Supremum of Gamma on a tilted face. Put h=K n^(-1/4), delta=O(h^8).
    assert sp.series(1/((1-h)*sp.sqrt(1+4*h)),h,0,2).removeO()==1-h
    # Smooth step used to plot a cell, derivative at the midpoint.
    t=sp.symbols('t',positive=True)
    switch=1/(1+sp.exp(1/t-1/(1-t)))
    assert switch.diff(t).subs(t,Q(1,2))==2
    assert sp.simplify(1/(1-4*t)**2-1-16*t+8*t*(1-14*t+32*t*t)/(1-4*t)**2)==0


def propagation():
    # Algebra in (U5)-(U6), its right/left matching and the energy identity (U19).
    x,y = sp.symbols('x y', positive=True)
    R,u,w = (sp.Function(s)(x,y) for s in ['R','u','w'])
    l,k = R.diff(x)/(2*R),R.diff(y)/(2*R)
    mixed=(k*w).diff(x)+(l*u).diff(y)
    mixed=mixed.subs({w.diff(x):l*u,u.diff(y):k*w})
    target=(R.diff(x,y)/(2*R)-R.diff(x)*R.diff(y)/(4*R**2))*(u+w)
    assert sp.simplify(mixed-target)==0
    j=1/sp.sqrt(R)
    assert sp.simplify(j.diff(x)+l*j)==0 and sp.simplify(j.diff(y)+k*j)==0
    assert sp.expand(w*(u-w)-(u**2+w**2)/2+(u-w)**2/2+w**2)==0
    A,E,n,f2,prod=sp.symbols('A E n f2 C',positive=True)
    De=1+2*f2/(n*A)-sp.sqrt(4*E/(n*A))*prod/E
    assert sp.simplify(sp.sqrt(A)*(1+2*f2/(n*A)-De)/2-prod/sp.sqrt(n*E))==0
    # Integrated edge error (E8) with weight exp(-omega*t).
    t,om=sp.symbols('t omega',positive=True)
    terms=n**(-2)+t/n+om/n*(t**2+t/om+n**(-9)*(t+n**(-14)))
    moments=sum(term*sp.factorial(i)/om**(i+1) for i,term in
                enumerate(reversed(sp.Poly(terms,t).all_coeffs())))
    assert sp.simplify(moments*n*om**2-(4+om/n+om/n**9+om**2/n**23))==0
    kappa=sp.Symbol('kappa',positive=True)
    assert sp.series(1-(1-3*kappa)**Q(1,3)-kappa,kappa,0,4).removeO()==kappa**2+5*kappa**3/3


def samples():
    data=json.loads((ROOT/'assets/oscillations-data.js').read_text().strip().split('=',1)[1][:-1])
    for name, group, count in [('oscillations','cells',45),('radial-cap','caps',109)]:
        with (ROOT/f'data/{name}.csv').open() as f:
            records=list(csv.DictReader(f))
        assert len(records)==len(data[group])==count
        for row, saved in zip(records,data[group]):
            assert all((row[k]==str(v) if type(v) is bool else float(row[k])==v) for k,v in saved.items())
    assert len({(r['power'],r['width'],r['amplitude']) for r in data['cells']})==45
    # Verify analytically bounded e and d via independent quadrature of the first, middle
    # and last cell. Integrate the pulse in its own coordinate to resolve narrow peaks.
    nodes,weights=np.polynomial.legendre.leggauss(100)
    z=nodes*.25
    square=np.exp(-2/(1-(4*z)**2))
    q=weights*square
    q/=q.sum()
    for row in data['cells']:
        a,b=1.25,1.75
        k,delta,u,w,N=[row[key] for key in ('k','delta','u','length','count')]
        assert N*w==.5 and math.isclose(row['span'],w*delta)
        assert row['variation']==u*N and math.isclose(row['slope'],8*u/(w*delta),rel_tol=2e-15)
        mu=lambda r:r*(1-k-row['cosm']*r*r/3)/2
        total=mu(b)-mu(a)
        assert abs(row['mass']-total)<1e-15
        for i in [0,N//2,N-1]:
            x=a+i*w
            r=x+w*(.5+delta*z)
            mass=mu(x)-2*w+(mu(x+w)-mu(x))*(q.cumsum()-q/2)
            F=1-2*mass/r-row['cosm']*r*r/3
            assert np.all((k+3*w/b<=F)&(F<=k+5*w/a))
            rate=np.dot(q,1/np.sqrt(F+u*u))
            assert row['energyMin']<=rate*total<=row['energyMax']
            # Proper length including the two vacuum flanks and the two smooth ramps.
            integral=0
            for lo,hi in [(0,(1-delta)/2),((1-delta)/2,.5-delta/4),
                          (.5-delta/4,.5+delta/4),(.5+delta/4,(1+delta)/2),((1+delta)/2,1)]:
                y=(hi+lo+(hi-lo)*nodes)/2
                t=np.clip(4*(.5-abs(y-.5)/delta),1e-5,1-1e-5)
                U=u/(1+np.exp(np.clip(1/t-1/(1-t),-700,700)))
                m=mu(x)-2*w+(mu(x+w)-mu(x))*np.interp((y-.5)/delta,z,q.cumsum()-q/2,left=0,right=1)
                R=x+w*y
                gamma=np.sqrt(U*U+1-2*m/R-row['cosm']*R**2/3)
                integral+=np.dot(weights,np.sqrt(k)/gamma)*(hi-lo)/2
            assert row['lossMin']<=1-integral<=row['lossMax']
    for j,row in enumerate(data['caps'],12):
        assert row['tick']==j and row['cap']==j/12
        ratio=max(0,1-(2/3)/(2*row['cap']*.25))
        assert abs(row['ratio']-ratio)<1.e-14 and row['empty']==(j<=16)
        assert abs(row['limit']-2*(2+.5-2*.5**2+math.log(.5))*ratio)<1.e-13


def inequalities():
    rng=random.Random(310)
    for i in range(4000):
        d=Q(rng.randint(1,1000),16000)
        assert (1-4*d)**(-2)-1<=16*d
        g=Q(1,rng.randint(2,10**4))
        G=Q(rng.randint(1,10**3))
        s=Q(1,rng.randint(2,10**3))
        gamma=g+(G-g)*Q(rng.randint(0,100),100)
        weight=1-(1-s)*gamma/G
        assert weight>=s and (1/weight-1)*g/gamma<=g/(s*G)
        if gamma>2*g:
            assert g/gamma<=1-g/gamma


if __name__=='__main__':
    identities()
    propagation()
    samples()
    inequalities()
    print('Constraints, transfer identities, edge moments, smooth step, 135 cells, 109 cap values, 4000 rational inequalities passed.')
