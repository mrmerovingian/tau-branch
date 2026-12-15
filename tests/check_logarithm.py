"""Independent algebra and quadratures for the logarithmic term, not a PDE solver."""
from pathlib import Path
import csv
import json
import math
import numpy as np
import sympy as s
import mpmath as mp

ROOT = Path(__file__).resolve().parents[1]


def symbolic():
    # Compute the two logarithmic derivatives directly from the null constraints.
    r,p,Y,c,a,b,om,V,W,q,F=s.symbols('r p Y c a b Om V W q F',positive=True)
    dq=lambda q: 2*V*q-q*q/(2*r*r)+W*W
    # a=|du_Sigma|, b=dV, om=Omega^2
    rate=(c*om*a/2-dq(-Y)*b)/Y-(p*a+Y*b)/(2*r*r)
    assert s.simplify(rate-(2*V*b+(c*om/(2*Y)-p/(2*r*r))*a-W**2*b/Y))==0
    assert s.simplify(dq(q)/q+q/(2*r*r)-2*V-W*W/q)==0
    assert s.simplify((om/Y).subs(om,F**-1*p*Y/r**2)-p/(r*r*F))==0
    rho,N=s.symbols('rho N',positive=True)
    v=rho/r
    Z=v*v+(1-v)**2
    uR=1/(2*r*r)
    wR=-1/(2*rho**2)+s.integrate(1/(4*(rho**2+q)**2),(q,0,r*r-rho*rho))
    uL=uR*(1-v)
    wL=wR+uR*v
    left=Z.subs(r,1)+s.integrate(Z/r**2-4*(v*uL+(1-v)*wL),(r,rho,1))
    right=s.integrate(-4*wR,(r,1,N))
    D=N/rho**2+(s.log(rho)-s.Rational(1,2))/rho+3*rho/2-1/N
    assert s.simplify(left+right-D)==0
    fixed_r=4*(v*uL+(1-v)*wL)-s.diff(Z,r)/r
    assert s.simplify(1/rho-s.integrate(fixed_r,(r,rho,1))-left)==0
    n,K=s.symbols('n K',positive=True)
    alpha=K/(n*c-K)
    assert s.simplify(c*alpha/(1+alpha)-K/n)==0
    assert s.simplify(1/(1+K/(n*c-2*K))-(1-alpha))==0
    y=s.symbols('y',positive=True)
    B=N/(1+y)
    lam=(1-y**2*(3+2*y))/N**2
    assert s.simplify(1-lam*B*B-2*y)==0
    assert s.simplify(1-2*N/(3*B)-lam*B*B/3)==0


def table():
    with (ROOT/'data/logarithm.csv').open(encoding='utf8') as f:
        rows=list(csv.DictReader(f))
    raw=(ROOT/'assets/logarithm-data.js').read_text().strip()
    data=json.loads(raw.removeprefix('window.logTerms=').removesuffix(';'))
    assert len(rows)==273
    mp.mp.dps=140
    counts=set()
    for row in rows:
        m,k=row['mode'],int(row['power'])
        counts.add((m,k))
        N,rho,E=[mp.mpf(row[t]) for t in ('N','rho','E')]
        kap=mp.power(10,-k)
        ln=-mp.log(kap)
        eps={'power':mp.sqrt(kap),'balance':kap*ln**2,'critical':3*kap}[m]
        assert eps>3*kap-3*kap**2+kap**3
        lam=(1-eps)/(N*N)
        # Smaller positive zero via the trigonometric cubic, not fixed-point iteration.
        B=2*mp.sin(mp.asin(mp.sqrt(1-eps))/3)/mp.sqrt(lam)
        assert 1<B<N
        c0=1-lam*B*B
        area=2*(N+rho-2*rho**2+2*rho*mp.log(rho))
        D=N/rho**2+(mp.log(rho)-mp.mpf('.5'))/rho+3*rho/2-1/N
        C=4*E*N**2*D/area
        geo=2*(N-B)
        tr=C*mp.sqrt(kap)*mp.log(1/c0)
        scale=mp.sqrt(eps) if m=='power' else mp.sqrt(kap)*ln
        for name,ex in dict(kappa=kap,epsilon=eps,c0=c0,A_N=area,
                            C_star=C,geometric=geo,transport=tr,scale=scale,
                            geometric_scaled=geo/scale,transport_scaled=tr/scale).items():
            assert abs(mp.mpf(row[name])/ex-1)<mp.mpf('3e-14'),(m,k,name)
        assert data[m][k-6]==[float(row[t]) for t in ('geometric_scaled','transport_scaled','scale')]
        assert float(row['C_star'])==data['C']
        assert math.isclose(data['width']*(data['left']+data['right']),data['C'],rel_tol=2e-15)
    assert counts=={(m,k) for k in range(6,97) for m in ('critical','balance','power')}

def responses():
    # Kottler §2, both integrals evaluated separately with complex-step differentiation.
    nodes,weight=np.polynomial.legendre.leggauss(70)
    x=(nodes+1)*.5
    weight=weight*.5

    def p(z,h,t):
        r2=t+z+h
        y=h[:,None]*x
        X=z[:,None]*y/(t*(t+z[:,None]+y))
        # G(X) via complete elliptic integral, AGM = arithmetic-geometric mean.
        a,b=1.,np.sqrt(1+X)
        for _ in range(9):
            a,b=(a+b)*.5,np.sqrt(a*b)
        return h/(2*np.sqrt(r2))*np.sum(weight/(a*np.sqrt(t+z[:,None]+y)),axis=-1)

    def integral(N,rho,h):
        t=rho*rho
        lower=np.sqrt(t+h)
        a=0.
        for left,(lo,hi) in enumerate([(1.,N),(lower,1.)]):
            r=lo+x*(hi-lo)
            z=r*r-t-h
            y=np.full_like(z,h,dtype=complex)
            u=p(z,y,t)+left*rho/r
            w=p(y,z,t)+(1-left)*rho/r
            a+=2*(hi-lo)*np.sum(weight*(u*u+w*w))
        return a

    max_rel=0
    for N in [1.02,1.5,2.,3.]:
        for rho in [.25,.4,.5,.85,.985]:
            eps=1.e-22
            a=integral(N,rho,1j*eps)
            area=2*(N+rho-2*rho**2+2*rho*math.log(rho))
            D=N/rho**2+(math.log(rho)-.5)/rho+1.5*rho-1/N
            max_rel=max(max_rel,abs(a.real/area-1),abs(-a.imag/eps/D-1))
            assert D>0
    print('20 response integrals, largest relative error:',max_rel)
    assert max_rel<1.e-8


def profile():
    # Directly integrate the exact profile (P2) on a logarithmic scale.
    mp.mp.dps=68
    for N,rho,E in [(mp.mpf(2),mp.mpf('.5'),mp.mpf('.25')),
                    (mp.mpf('1.3'),mp.mpf('.8'),mp.mpf('.6'))]:
        A=lambda b:2*(b+rho-2*rho**2+2*rho*mp.log(rho))
        for power in [7,13,26]:
            n=mp.mpf(10)**power
            eps=3/n**2
            lam=(1-eps)/(N*N)
            B=2*mp.sin(mp.asin(mp.sqrt(1-eps))/3)/mp.sqrt(lam)
            K=4*E/A(B)+n**(-mp.mpf('.25'))
            end=B**2-300/n
            den=1-lam*end-2*K/n
            base=1-lam*rho**2-2*K/n
            Q=lambda R: K*mp.log((1-lam*R-2*K/n)/den)/(n*lam)
            start=mp.findroot(lambda R:R-rho**2-Q(R),rho**2)
            assert rho**2<start<1<end and Q(end)==0
            for j in range(51):
                R=start+(end-start)*j/50
                c=1-lam*R
                dQ=mp.diff(Q,R)
                alpha=-dQ/(1-dQ)
                assert 0<alpha<mp.mpf('.25') and abs(c*alpha/(1+alpha)-K/n)<mp.mpf('1e-57')
            # Integral over radius squared, with an independent primitive.
            f=lambda v:v*(mp.log(v/den)-1)
            exact=K*(f(base)-f(den))/(n*lam**2)
            value=mp.quad(lambda y:Q((1-2*K/n-den*mp.exp(y))/lam)*den*mp.exp(y)/lam,
                          [0,mp.log(base/den)])
            assert abs(value/exact-1)<mp.mpf('1e-35')


if __name__=='__main__':
    symbolic()
    table()
    responses()
    profile()
    print('Null identities, 273 vacuum roots and 306 points on six inverse profiles passed.')
