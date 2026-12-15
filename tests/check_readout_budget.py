"""Independent formula and canonical covariance checks for the budget diagrams."""
import csv
from pathlib import Path
from math import asin,sqrt,pi,exp,log,sinh,cosh,asinh,erf
import numpy as np
from scipy.linalg import block_diag

DATA=Path(__file__).resolve().parents[1]/'data'


def data(key,n):
    with (DATA/(key+'.csv')).open() as fp:
        rows=list(csv.DictReader(fp))
    assert len(rows)==n
    return [{k:float(v) if v else None for k,v in r.items()} for r in rows]


def close(x,y):
    np.testing.assert_allclose(x,y,atol=0,rtol=2e-11)


def budget():
    for r in data('slice-energy',639):
        h=8*pi/(10.**r['j'])**2
        d=2*r['p']-1
        S=2.66e-14*r['quantum']**2
        T=1.e-15*r['quantum']**2
        n=(T/S)*r['excess']/h  # S*h can underflow at large L.
        close(sqrt(2*S/h)*(sqrt(n+1)+sqrt(n)),asin(d))
        close(1-exp(-2*2.66e-14*r['vacuum']**2/h),d*d)
        assert r['quantum']<=r['vacuum']
        close(r['necessary'],r['quantum'] if n>0 else r['vacuum'])
    for r in data('slice-gravity',486):
        eps=r['eps']
        cap=eps/2+sum(2*1.0151*eps+eps**2 for _ in range(3))+2e-18
        close(r['budget']*r['fraction'],cap*1.31e-4)
        close(1.33e15*(asin(2*r['p']-1)*8*pi/r['critical'])**2,r['budget'])
        close(r['at46']*1e92,r['critical'])
    print('Energy and scalar constraint inversions verified')


def displacement():
    for r in data('shift-energy',39):
        q,t=asin(2*r['p']-1),r['t']
        assert r['hi']>=r['angle']-1e-12
        if r['angle']>0:
            x=r['angle']
            close(t*(sqrt(x+1)+sqrt(x)),q)
        if r['p']<1:
            v=min(1,t**2/(-log(1-(2*r['p']-1)**2)))
            close(sinh(-log(v)/2)**2,r['gaussian'])
            assert r['lo']<=r['gaussian']+1e-12
    J=block_diag(*([np.array([[0.,1.],[-1.,0.]])]*3))
    I=np.eye(2)
    Z=np.diag([1.,-1.])
    for r in data('shift-loss',1600):
        e,t,n=r['eta'],r['t'],r['n']
        a,b=sqrt(e),sqrt(1-e)
        s=asinh(sqrt(n))
        # Signal, reference, vacuum. Receiver reconstructs a canonical pair.
        M=np.hstack([a/b*I,-a/b*Z,I])
        np.testing.assert_allclose(M@J@M.T,J[:2,:2],atol=2e-13)
        prep=np.block([[cosh(s)*I,sinh(s)*Z],[sinh(s)*Z,cosh(s)*I]])
        R=M@block_diag(prep,I)
        N=(a/b*exp(-s))**2
        np.testing.assert_allclose(R@R.T/2,(.5+N)*I,atol=3e-12)
        close((2*r['top']-1)**2,1-exp(-(a*t/b)**2))
        close(r['witness'],max(.5,r['top']-N/(1+N)))
        close(2*r['homodyne']-1,erf(a*t/sqrt(2*(1-e+e*exp(-2*asinh(sqrt(2*n)))))))
        assert .5<=r['best']<=r['top']+1.e-15
    print('Displacement, loss and symplectic receiver verified')


if __name__=='__main__':
    budget()
    displacement()
