"""Algebraic identities and independent profile calculations. No PDE solve."""
import csv
import json
import math
from pathlib import Path
import mpmath as mp
import numpy as np
import sympy as sp

ROOT = Path(__file__).resolve().parents[1]


def symbolic():
    n,r,L,K,v,P,W,q,p,Om,u,V,Y,r0,j,Z=sp.symbols(
        'n r Lambda K v P W q p Omega u V Y r0 j Z', positive=True)
    # Normalized orthonormal frame in the orbit metric.
    du,dV=1/(Om**2*V),V
    g=lambda a,b,c,d:-Om**2*(a*d+b*c)/2
    assert sp.simplify(g(du,dV,du,dV)+1)==0
    assert sp.simplify(g(-du,dV,-du,dV)-1)==0
    assert sp.simplify(g(du,dV,-du,dV))==0
    assert sp.simplify(-((-du*p-dV*q)+(du*p-dV*q))/2-dV*q)==0
    assert sp.simplify(r*((du*P+dV*W)/r+(-du*P+dV*W)/r)/2-dV*W)==0
    # Nonnegative difference between the local energy density and (F'/r)^2.
    a,b0=sp.symbols('Tphi ephi', real=True)
    assert sp.expand((a**2+b0**2)/2-((a+b0)/2)**2-(a-b0)**2/4)==0
    # Check measure change, the source of (9), and exact density in log c.
    c=1-L*r**2
    dratio=r*(1+v)/Y
    Z0=q*r/(r0*Y)
    assert sp.simplify(Z0*r0*(1+v)-q*dratio)==0
    assert sp.simplify((W**2/q)*dratio*Z0-n*(W*dratio/sp.sqrt(n))**2/(r0*(1+v)))==0
    k=2*r*K**2/(n*c)
    b=n*n*c/(2*r)
    assert sp.simplify(b*k-n*K**2)==0
    assert sp.simplify(sp.diff(-sp.log(c),r)*K**2/(n*L)-k)==0


def table():
    # Use a trigonometric cubic at high precision, directly subtract the radii,
    # and check csv and the independent static browser asset.
    mp.mp.dps=135
    raw=(ROOT/'assets/scales-data.js').read_text().strip()
    js=json.loads(raw.removeprefix('window.scaleProfiles=').removesuffix(';'))
    with (ROOT/'data/scales.csv').open(encoding='utf8') as f:
        rows=list(csv.DictReader(f))
    assert len(rows)==43*61 and len(js)==43
    seen=set()
    worst=0
    for p in range(6,49):
        n=mp.mpf(10)**p
        eps=3/n**2
        lam=(1-eps)/4
        B=2*mp.sin(mp.asin(mp.sqrt(1-eps))/3)/mp.sqrt(lam)
        a=B-mp.mpf('.1')
        c=lambda r:1-lam*r*r
        L=-mp.log(c(B))
        K=1/mp.sqrt(2*B-2*mp.log(2))
        assert 1<a<B<2
        for d in rows[(p-6)*61:(p-5)*61]:
            i=round(float(d['xi'])*100)
            assert int(d['power'])==p
            seen.add((p,i))
            xi=mp.mpf(i)/100
            r=mp.sqrt((1-c(B)**xi)/lam)
            assert a<r<B
            width=B-r
            q=K*K*mp.log(c(r)/c(B))/(n*lam)
            share=mp.log(c(r)/c(B))/mp.log(c(a)/c(B))
            amp=mp.sqrt(n)*K*width
            power=mp.mpf('.5')-xi
            factor=2**xi/mp.sqrt(4-2*mp.log(2))
            for name,reference in dict(c0=c(B),L=L,radial_width=width,Q_reference=q,
                Q_share=share,Q_limit=1-xi,F_reference=amp,F_share=width/(B-a),
                F_leading=factor*n**power,F_coefficient=factor,slope=power).items():
                val=mp.mpf(d[name])
                error=abs(val/reference-1) if reference else abs(val)
                worst=max(worst,float(error))
                assert error<mp.mpf('7e-14'),(p,i,name,error)
            assert js[p-6][i-20]==[float(d[k]) for k in ('Q_share','F_share','F_reference')]
    assert seen=={(p,i) for p in range(6,49) for i in range(20,81)}
    print(len(rows),'coefficient and width checks. Max relative error',worst)

def integrals():
    # Independent Gauss quadrature in log c. Use the exact measure derivative.
    nodes,w=np.polynomial.legendre.leggauss(96)
    def integral(fn,a,b):
        x=(a+b)*.5+nodes*((b-a)*.5)
        return (b-a)*.5*(w@fn(x))
    raw=(ROOT/'assets/scales-data.js').read_text().strip()
    js=json.loads(raw.removeprefix('window.scaleProfiles=').removesuffix(';'))
    for p in [6,12,24,36,48]:
        n=10.**p
        lam=(1-3/n**2)/4
        # Newton on the rescaled equation for n*c0.
        v=2.
        for _ in range(7):
            v-=(3*v*v+v**3/n-12)/(6*v+3*v*v/n)
        c0=v/n
        L=-math.log(c0)
        B=math.sqrt((1-c0)/lam)
        a=B-.1
        start=-math.log(1-lam*a*a)
        K=1/math.sqrt(2*B-2*math.log(2))
        radius=lambda z: np.sqrt((1-np.exp(-z))/lam)
        dr=lambda z: np.exp(-z)/(2*lam*radius(z))
        mass=lambda z:2*radius(z)*K*K*np.exp(z)*dr(z)/n
        for i in [20,25,45,50,55,75,80]:
            cut=L*i/100
            q=integral(mass,cut,L)/integral(mass,start,L)
            width=integral(dr,cut,L)
            assert np.allclose(js[p-6][i-20],[q,10*width,math.sqrt(n)*K*width],
                               rtol=5e-13,atol=0)
    print('35 quadratures of both profiles passed.')


def threshold():
    # Signed selection errors on a leading profile, without asserting a
    # value for the bounded remainder of any individual spacetime.
    Kstar=4/(4-2*math.log(2))
    for p in [12,24,48,96,192]:
        n=10.**p
        L=math.log(n)-math.log(2)
        Q=Kstar*L/n
        for sign in [-1,1]:
            for shift in [1.,math.sqrt(L)]:
                error=sign*shift/n
                portion=.5+error/Q
                assert 0<portion<1
                logscale=.5*math.log(n)-(1-portion)*L
                assert abs(logscale-.5*math.log(2)-sign*shift/Kstar)<1e-12
    print('20 trigger displacements checked.')


if __name__ == '__main__':
    symbolic()
    table()
    integrals()
    threshold()
