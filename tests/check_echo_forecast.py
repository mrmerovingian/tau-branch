"""Independent joint Gaussian forecast and checks for accidental use of later fluxes."""
from hashlib import sha256
from pathlib import Path
import sys
import numpy as np
from scipy.linalg import block_diag, helmert
from scipy.stats import chi2
from check_echo_predict import direct_cov, ROOT
sys.path.insert(0,str(ROOT/'analysis'))
import echo_forecast as fc
import echo_predict as ep


def panel(opt,ir,p,tau,sigma,floor):
    t,o,err,_=opt
    s,b,y,e=ir
    train=s<=58847
    n=len(t)+sum(train)
    assert n==105 and len(s)==44
    X,K=direct_cov(ir,np.r_[t,s],p,tau)
    disc=fc.disk_amplitude()[b]
    mixed=X[:,len(t):]*disc[None,:]
    K+=mixed+mixed.T+np.outer(disc,disc)*np.exp(-abs(s[:,None]-s)/tau)
    X=X[:,:len(t)]+disc[:,None]*np.exp(-abs(s[:,None]-t)/tau)
    C=np.block([[np.exp(-abs(t[:,None]-t)/tau),X.T],[X,K]])*sigma**2
    base=np.array([np.median(y[train&(b==k)]) for k in (0,1)])
    V=C+np.diag(np.r_[err**2,e**2+(floor*base[b])**2])
    # Stack the 79 optical and 26 early IR datapoints. Three unconstrained levels.
    A=block_diag(np.ones((len(t),1)),np.eye(2)[b])
    normal=np.block([[V[:n,:n],A[:n]],[A[:n].T,np.zeros((3,3))]])
    right=np.c_[V[n:,:n],A[n:]]
    weights=np.linalg.solve(normal,right.T).T
    assert np.max(abs(weights[:,:n]@A[:n]-A[n:]))<1.e-10
    return weights[:,:n]@np.r_[o,y[train]],V[n:,n:]-weights@right.T


def test():
    assert sha256((ROOT/'notes/echo-forecast.md').read_bytes()).hexdigest()=='69ad83000d59adeabe1c02775eb90933c9a4f9b29e7851a3e671ac73fe0fa1c6'
    opt=ep.inputs()[0]
    ir=fc.epochs()
    t,b,z,e=ir
    test=t>58847
    assert max(opt[0])<58847 and sum(test)==18 and min(t[test])>59000
    p=ep.patches(*fc.PRIMARY)
    table=ep.records('dust-radii-future')
    curves=ep.records('dust-radii-future-flux')
    shifts=ep.records('dust-radii-shift')
    assert len(shifts)==72 and len(table)==81 and len(curves)==1458
    for k in ('wopt','wfull'):
        assert abs(sum(ep.values(shifts,k))-1)<1.e-12
    for x in shifts:
        assert abs(float(x['qlevel'])+float(x['qshape'])-float(x['q']))<1.e-8
    for r in table:
        assert abs(chi2.sf(float(r['q']),18)-float(r['p']))<1e-11
    P,w=ep.conditioning(opt,0,240,.07)
    K,X=fc.kernels(opt,ir,p)['echo']
    mean=X@w
    cov=.07**2*(K-X@P@X.T)
    for floor in fc.FLOORS:
        pick=lambda r: (r['origin'],r['mode'],int(r['mix']),int(r['angle']))==fc.PRIMARY and float(r['floor'])==floor
        a=list(filter(pick,curves))
        y,V=panel(opt,ir,p,240,.07,floor)
        assert len(a)==len(y)==18
        assert max(abs(y-ep.values(a,'pred')))<1.e-8
        assert max(abs(np.sqrt(np.diag(V))-ep.values(a,'sd')))<1.e-8
        # Erase all held out values. Forecast remains unchanged.
        modified=(t,b,np.where(test,np.nan,z),e)
        y0,W,_=fc.forecast(modified,mean,cov,floor)
        assert np.max(abs(W-V))<1.e-9 and np.max(abs(y0-y))<1.e-8
        row=next(filter(pick,table))
        r=z[test]-y
        q=r@np.linalg.solve(V,r)
        assert abs(q-float(row['q']))<1.e-5
        if floor==.01:
            assert min(r)>0 and .03862<chi2.sf(q,18)<.03863
            H=block_diag(helmert(9),helmert(9))[:,np.argsort(np.argsort(b[test],kind='stable'))]
            assert max(abs(H@np.eye(2)[b[test]]).ravel())<1e-12
            a=next(j for j in shifts if float(j['tau'])==240 and float(j['sigma'])==.07)
            assert abs((H@r)@np.linalg.solve(H@V@H.T,H@r)-float(a['qshape']))<1.e-5
            print('joint covariance',q,chi2.sf(q,18))
    print('Protocol hash, 81 forecasts, 72 sensitivity checks, hidden-value test and independent block solve OK')


if __name__=='__main__':
    test()
