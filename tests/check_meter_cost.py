"""Cross-check Hamiltonian flow, Gaussian decisions and energy bounds."""
import csv
from pathlib import Path
import numpy as np
from scipy.linalg import expm,block_diag
from scipy.optimize import minimize_scalar
from scipy.integrate import quad
from scipy.special import ndtr,ndtri

DATA=Path(__file__).resolve().parents[1]/'data'


def rows(name,n):
    with (DATA/(name+'.csv')).open() as f:
        a=[{k:float(v) if v else None for k,v in r.items()} for r in csv.DictReader(f)]
    assert len(a)==n
    return a


def close(x,y):
    np.testing.assert_allclose(x,y,rtol=3e-9,atol=3e-12)


def cost():
    for r in rows('meter-cost',483):
        t,v,p,R=[r[k] for k in ('t','v','target','kick')]
        q=ndtri(p)
        close(ndtr(t/np.sqrt(v+1/(4*R))),p)
        close(r['ceiling'],ndtr(t))
        assert (r['no_squeeze'] is None)==(t<=q)
        if t>q:
            close(ndtr(t/np.sqrt(1+1/(4*r['no_squeeze']))),p)
        C=lambda z:(t*t+z+1/z-2+1/((t/q)**2-z))/4
        opt=minimize_scalar(C,method='bounded',bounds=(0,min(1.,(t/q)**2)),options={'xatol':1e-15})
        close(opt.fun,r['total'])
        close(C(v),r['total'])
        m=2*ndtr(t/np.sqrt(v))-1
        assert 2*p-1<m and r['lower']<=r['gauss_lower']*(1+1e-12)<R
        close(m*np.sin(2*t*np.sqrt(r['gauss_lower'])/m),2*p-1)
        a=1/np.hypot(1,q)
        close(r['opt_t']**2,q*q*(a+1/q))
        close(r['min_total'],(r['opt_t']**2+a+1/a-2+q)/4)
        assert r['total']>=r['min_total']
    print('483 costs and independent scalar minima')


def phase():
    J=block_diag(*([np.array([[0.,1.],[-1.,0.]])]*2))
    for j,r in enumerate(rows('meter-pulse',161)):
        T=r['phase']
        if j==0:
            assert r['cost_box'] is None and r['cost_switch'] is None
            continue
        g=1/T
        d=g*g
        K=np.array([[1,0,0,g],[0,1,0,0],[0,0,0,0],[g,0,0,d]])
        assert np.linalg.eigvalsh(K)[0]>-1e-12
        F=expm(J@K*T)
        close(F.T@J@F,J)
        a=np.array([np.cos(T/2),np.sin(T/2)])
        close(F[2,:2],a*r['gain'])
        close(F[2,3]-d*T,-r['shear'])
        close(F[:2,3]@F[:2,3]/2,r['kick'])
        for key,B in [('fixed',r['shear']),('raw',0)]:
            measure=F[2]+(B-d*T)*F[3]
            sd=np.linalg.norm(measure*np.sqrt([.5,.5,.25,1]))
            close(ndtr(abs(measure[:2]@a)*np.sqrt(2)/sd),r[key])
        alpha=(j%40)*np.pi/80
        def response(f):
            points=[alpha+(k+.5)*np.pi for k in range(5) if 0<alpha+(k+.5)*np.pi<T]
            return quad(lambda x:f(x)*np.sign(np.cos(x-alpha)),0,T,points=points)[0]
        close(np.hypot(response(np.cos),response(np.sin)),r['switched'])
        assert r['switched']+1e-12>=r['box']
        for mode in ['box','switch']:
            I=r['box' if mode=='box' else 'switched']
            if not I:
                assert r['cost_'+mode] is None
                continue
            q=ndtri(.95)
            z=1/np.hypot(q,1)
            kick=q/(4*np.hypot(1,1/I))
            t=q*np.sqrt(z+1/(4*kick))
            val=(t*t+z+1/z-2)/4+kick+kick/I**2
            close(val,r['cost_'+mode])
    print('161 times, symplectic flow, pulse shape and energy')


def scale():
    q=ndtri(.95)
    for r in rows('meter-scale',351):
        for value,key in [('hi','minL'),('lo','enoughL')]:
            hbar=8*np.pi/r[key]**2
            close(r[value]*np.sqrt(2*r['omega']*r['V']/hbar),q)
        assert r['lo']>0 and r['minL']<r['enoughL']
    print('351 scale brackets')


if __name__=='__main__':
    cost()
    phase()
    scale()
