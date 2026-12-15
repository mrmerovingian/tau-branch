"""Independent checks of receiver formulas. No claim to verify the PDE proofs."""
import csv
from pathlib import Path
import sys
import math
import mpmath as mp
import numpy as np
import sympy as sp

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'analysis'))
from sensing import bounds, probability, clock


def profiles():
    # Direct Gauss quadrature of the clipped generator on its ramp.
    points,weights=np.polynomial.legendre.leggauss(18)
    seen=set()
    with (ROOT/'data/sensing.csv').open(encoding='utf-8') as f:
        for row in csv.DictReader(f):
            L,lam,a,b,exact,low,high,limit=map(float,row.values())
            seen.add((L,lam,a,b))
            gain=math.pi*b
            corner=min(lam,a+math.log(2)/L)
            ramp=max(0.,corner-a)
            w=np.exp(L*ramp*(points+1)/2)
            angle=gain*(max(0.,lam-corner)+ramp/2*(weights@np.clip(w-1,0,1)))
            assert abs(probability(angle)-exact)<2e-14
            assert .5<=low<=high+1e-15 and high<=exact<=limit+1e-15<=1.000000000000002
            assert high-low<=gain/(2*L)+2e-15
            step=math.log(1+2*L*math.exp(2*a*L))/(2*L)
            assert abs(high-min(exact,probability(gain*max(0,lam-step))))<3e-14
            assert abs(math.expm1(2*L*step)/math.exp(2*L*a)/(2*L)-1)<2e-13
            active=max(0.,lam-math.log(2*math.sqrt(L/2)*math.exp(L*a))/L)
            effective=0 if not active else min(gain,math.pi/(4*active))
            assert abs(probability(max(0.,active-1/(2*L))*effective)-low)<3e-14
    assert len(seen)==12740
    print(len(seen),'integrals and noise brackets.')


def qubit():
    rng=np.random.default_rng(32716)
    y=np.array([[0,-1j],[1j,0]])
    for _ in range(256):
        U=rng.normal(size=24)
        cap=rng.uniform(0,4,size=U.shape)
        slope=rng.uniform(.1,10,size=U.shape)
        noise=rng.uniform(0,1)
        weight=rng.dirichlet(np.ones(len(U)))
        m=np.minimum(cap,slope*np.maximum(abs(U)-noise,0))
        action=m@weight
        b=min(1,math.pi/(4*action)) if action else 1
        states=[]
        for bit in (-1,1):
            w=bit*U+noise*rng.uniform(-1,1,size=U.shape)
            H=b*np.sign(U)*np.clip(slope*w,-m,m)
            state=np.ones(2,dtype=complex)/math.sqrt(2)
            for v,t in zip(H,weight):
                state*=np.exp(np.array([-1j,1j])*v*t)
            assert abs((1+bit*np.vdot(state,y@state).real)/2-probability(action))<3e-15
            states.append(np.outer(state,state.conj()))
        optimal=.5+.25*np.linalg.svd(states[0]-states[1],compute_uv=False).sum()
        assert abs(optimal-probability(action))<3e-15
    print('256 pairs of noisy signed records. Evolution, readout and trace norm.')


def correction():
    for lam,a,g in [(.25,.125,math.pi),(.7,.4,1.),(.4,.2,2.)]:
        target=g*math.cos(2*g*(lam-a))/2
        for L in [1e3,1e5,1e7,1e9]:
            r=bounds(L,lam,a,g)
            for col in ('lower_L2','upper_L2'):
                diff=r['exact_pointwise']-r[col]
                assert abs(L*diff-target*math.log(L))<2*g
    print('24 checks of the logarithmic correction below saturation.')


def geometry():
    mp.mp.dps=55
    for N in [1.01,1.2,1.5,2,3,5,10]:
        val=mp.quad(lambda s: (1-(s/N)**2)/(2*s),[1,N])
        assert abs(float(val)-clock(N))<4e-16
    u=sp.Symbol('u',positive=True)
    t=sp.sqrt(1-u)
    gap=-sp.log(t)/2-(1-t**2)/4
    assert sp.series(gap,u,0,3).removeO()==u**2/8
    c,F,r,v=sp.symbols('c F r v',positive=True)
    lhs=(c/F-1)/r-(c/F-1)*(1+v)/(2*r)
    assert sp.simplify(lhs-(c/F-1)*(1-v)/(2*r))==0
    # Limiting cancellation moments (T12).
    moment=lambda a,w:mp.quad(lambda s:-mp.log(s),[a,a+w])
    z=lambda a,w:2*moment(a,w)-1
    assert z(mp.mpf('.05'),mp.mpf('.45'))>.29
    assert z(mp.mpf('.35'),mp.mpf('.55'))<-.44
    p=mp.findroot(lambda a:z(a,.5),(.05,.35))
    assert .05<p<.35 and abs(z(p,.5))<mp.mpf('1e-48')
    print('7 clock integrals, O6, quadratic term, opposite faces T12. Root:',mp.nstr(p,15))


if __name__=='__main__':
    profiles()
    qubit()
    correction()
    geometry()
