"""Independent controls for silent-exterior.md. Python 3 with SymPy and NumPy."""
from pathlib import Path
from math import sqrt, comb, pi
import csv
import json

import numpy as np
import sympy as sp

ROOT = Path(__file__).resolve().parents[1]


def read(name):
    with (ROOT/'data'/('silent-'+name+'.csv')).open() as file:
        data = [{k:float(v) for k,v in r.items()} for r in csv.DictReader(file)]
    assert all(np.isfinite(x) for r in data for x in r.values())
    return data


def algebra():
    # D of p^2-ln(2m); variation of the ray Jacobian and mass factor.
    r,b,m,J = sp.symbols('r b m J', positive=True)
    p,d = sp.symbols('p Dphi', real=True)
    F = 1-2*m/r
    lam,lr = b*F/2,b*m/r**2
    dm = r**2*d**2/(2*b)
    assert sp.cancel(2*p*(-lr*p-d)-dm/m+2*lr*(p+d/(2*lr))**2) == 0
    dF = F.diff(m)*dm+F.diff(r)*lam
    assert sp.cancel(lr-dF/F-2*dm/(r*F)) == 0
    # Observer frame in (v,r), dual null coordinates, boost relation.
    G = sp.Matrix([[-2*b*lam,b],[b,0]])
    frame = sp.Matrix([[1/(b*sp.sqrt(F)),1/(b*sp.sqrt(F))],[0,sp.sqrt(F)]])
    assert (frame.T*G*frame-sp.diag(-1,1)).applyfunc(sp.simplify)==sp.zeros(2)
    g=sp.Symbol('g', positive=True)
    vv,vr=frame*sp.Matrix([(g+1/g)/2,(g-1/g)/2])
    du=(lam*vv-vr)/J
    assert sp.simplify(du-sp.sqrt(F)/(2*J*g))==0
    assert sp.simplify(vv/du-2*J*g**2/(b*F))==0

    # Exact far-field extremal curve and mass identity.
    t,x = sp.symbols('t x',positive=True)
    f,L = sp.Function('f')(t),sp.Function('L')(x)
    R=t+x/2
    assert sp.expand((f.diff(t)-f/R)**2-f.diff(t)**2+(f**2/R).diff(t))==0
    assert sp.cancel((L.diff(x)-L/(x+2))**2-L.diff(x)**2+(L**2/(x+2)).diff(x))==0
    p = sp.Function('p')(t)
    z = (1-p)**(-sp.Rational(1,3))
    assert sp.simplify(3*z.diff(t)/z**4-p.diff(t))==0
    # H' and its sign change used in concavity.
    w,c=sp.symbols('w c',positive=True)
    T=c*w**sp.Rational(2,3)
    H=w/(1+T)**4
    assert sp.simplify(H.diff(w)-(1-5*T/3)/(1+T)**5)==0
    assert sp.cancel(((1-5*t/3)/(1+t)**5).diff(t)-20*(t-1)/(3*(1+t)**6))==0
    print('Exact identities (6), (8), (12), (15), (18), (20), (24) OK')


def simpson(a,b,n):
    assert n%2==0
    w=np.ones(n+1)
    w[1::2]=4
    w[2:n:2]=2
    return np.linspace(a,b,n+1),w*((b-a)/(3*n))


def verify_limits():
    # Composite Simpson, closed trig primitive for integral of f'^2, and
    # direct integration of H via Simpson. No Gauss nodes from the solver.
    table=read('limits')
    assert len(table)==1
    lim=table[0]
    t,w=simpson(1,2,512)
    phi=(t-1)*pi
    f=np.sin(phi)**6
    def even(k):
        return (comb(2*k,k)*(t-1)+sum((-1)**j*comb(2*k,k-j)*np.sin(2*j*phi)/(pi*j)
                                    for j in range(1,k+1)))/4**k
    m=.5+9*pi**2*(even(5)-even(6))
    assert abs(m[-1]-lim['M_inf'])<1e-14
    assert abs(lim['E']-189*pi**2/1024)<1e-14
    assert abs(lim['F4']-w@f**4)<1e-14
    assert abs(lim['J_coeff']-4*sqrt(2*(w@f**4)/3))<1e-14
    def kernel(x):
        a=t+x[:,None]/2
        return np.sum((m-.25*f**2/a)*w*f/a**3,axis=1)
    x,ws=simpson(0,5,4096)
    h=kernel(x)
    assert abs(h[0]-lim['H_0'])<5e-14
    assert abs(ws@h-lim['L_5'])<3e-13
    assert abs(.5*(ws@h**2-(ws@h)**2/7)-lim['mass_5'])<3e-13
    s,wt=simpson(0,1,2048)
    # The limit of the transformed integrand at 1 vanishes.
    mass=.5*(wt[:-1]@((kernel(s[:-1]/(1-s[:-1]))/(1-s[:-1]))**2))
    assert abs(mass-lim['mass_inf'])<1e-13
    a,wa=simpson(0,1.5,3072)
    values=kernel(a)
    L=np.cumsum((values[:-2:2]+4*values[1::2]+values[2::2])/(2048*3))
    assert abs(L[1023]-lim['L_1'])<2e-13
    _,wj=simpson(1,1.5,512)
    assert abs(wj@L[1023:]**2-lim['inner_1'])<1e-13
    trial=2*sqrt(2)*(w@(f**2/(4.5-t)**2))
    runs=read('shell')
    assert [row['N'] for row in runs]==[32,64,128,256,512,1024]
    # m'+k m=f_0 for the initial radial constraint. Integrating factor.
    T,W=simpson(1,2,4096)
    f0=np.sin(pi*(T-1))**6
    P=6*pi*np.sin(pi*(T-1))**5*np.cos(pi*(T-1))-f0/T
    density=P**2/4
    _,weights=simpson(1,2,2048)
    previous=None
    for row in runs:
        n=row['N']
        k=2*density/(n*T)
        K=np.r_[0,np.cumsum((k[:-2:2]+4*k[1::2]+k[2::2])/(4096*3))]
        M=(.5+weights@(density[::2]*np.exp(K)))*np.exp(-K[-1])
        assert abs(M-row['M']) < 2e-12
        assert abs(trial-row['limit'])<5e-14
        assert abs(row['dm']-row['dm_flux'])<=row['residual']+1e-14
        assert row['residual']<1e-11 and row['samples']==1+int(row['tau'])
        assert max(row[k] for k in ('d_integral','d_discrete','d_dm'))<1e-11
        errors=np.abs([row['integral']-trial,row['discrete']-trial,
                       n*n*row['dm_flux']-lim['mass_5'],row['M']-lim['M_inf']])
        if previous is not None:
            assert np.all(errors<.56*previous)
        previous=errors
    print('Independent Simpson values for (19)–(21), six masses, refinement OK')
    return trial


def matched():
    from math import erf
    data = json.loads((ROOT/'assets/silent-data.js').read_text().split('=',1)[1].strip().rstrip(';'))
    echoes, runs, slices = read('echo'),read('shell'),read('slices')
    assert len(echoes)==len(runs)==len(data['series'])==len(data['echoes'])==6
    assert len(slices)==966
    prev=None
    for i,(echo,run) in enumerate(zip(echoes,runs)):
        n=run['N']
        assert echo['N']==n and abs(run['M']-echo['M'])<1e-10
        assert echo['samples']==1+int(echo['tau']) and echo['first']<0 and echo['last']<0
        assert echo['offset']+echo['samples']<=run['samples']
        assert 0<echo['discrete']<echo['matched']<run['discrete']
        assert max(echo['residual'],echo['radial'],echo['d_matched'],echo['d_discrete'])<1e-11
        diff = abs(n**2*echo['discrete']-read('limits')[0]['inner_1'])
        if prev is not None:
            assert diff<.6*prev
        prev=diff
        assert data['echoes'][i]==[n,echo['samples'],echo['discrete'],echo['matched']]
        group = data['series'][i]
        assert len(group)==161 and group==[list(row.values()) for row in slices[161*i:161*(i+1)]]
        assert group[96][5]==group[96][3] and group[32][5]==group[32][4] and group[-1][5]==group[-1][2]
        assert all(a[7]<=b[7] and a[10]<=b[10] for a,b in zip(group,group[1:]))
        assert abs(group[-1][10]-run['discrete'])<1e-12
        if int(n) in (32,128,1024):
            pp=tuple(round(50+50*erf(sqrt(8*echo[key])),3) for key in ('matched','discrete'))
            assert pp=={32:(81.100,50.296),128:(81.021,50.078),1024:(80.975,50.010)}[int(n)]
    print('Echo sign, equal count comparisons, clock and slice dataset OK')


def bounds(trial):
    # Verify interval certificates with exactly the rounded seed in every row.
    import sys
    from decimal import Decimal
    sys.path.insert(0,str(ROOT/'analysis'))
    import silent_bounds as cert
    p=cert.masses(2048)
    with (ROOT/'data/silent-bounds.csv').open() as f:
        rows=list(csv.DictReader(f))
    assert len(rows)==10 and [x['theta'] for x in rows]==list(cert.THETAS)
    for row in rows:
        n=int(row['cells'])
        assert n==2048
        theta=Decimal(row['theta'])
        l,h=cert.certificate(p,int(4*theta),int(Decimal(row['shoot'])*10**14))
        lo=int(Decimal(row['J_lo'])*10**14)
        hi=int(Decimal(row['J_hi'])*10**14)
        assert 0<lo*cert.S<=l*10**14<=h*10**14<=hi*cert.S
        assert 0<hi-lo<.00049*lo
        if theta==1:
            assert lo/10**14>trial
    # Independent midpoint discretization: no interval shooting or Fourier
    # primitive. This is a numerical cross-check, not the bound itself.
    n=4096
    y=2+(np.arange(n)+.5)*2/n
    weights=2/n*np.sin(pi*(y/2-1))**24
    theta=np.array([float(r['theta']) for r in rows])
    z=np.tile((np.cumsum(weights)-.5*weights.sum()/n)/weights.sum(),(len(rows),1))
    z=np.maximum(0,z)/(theta[:,None]+2)**3
    for _ in range(55):
        r=z**(1/3)
        q=r/(1+(y-2)*r)
        integ=(np.cumsum(q,axis=1)-.5*q)*(2/n)
        W=(1+(y-2)*r)**4*np.exp(-8*integ)
        a=np.sum(W*weights,axis=1)
        z=(np.cumsum(W*weights,axis=1)-.5*W*weights)/(a*(theta+2)**3)[:,None]
    R=(np.sqrt(a)*(theta+2)**1.5)[:,None]*np.exp(4*integ)
    J=(4/sqrt(3))*np.sum(weights/R,axis=1)
    for row,j in zip(rows,J):
        assert float(row['J_lo'])<j<float(row['J_hi'])
    print('All 10 certificates verified, independent midpoint estimates inside each interval')


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Run without -O')
    algebra()
    bounds(verify_limits())
    matched()
