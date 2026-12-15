"""Direct covariance, independent elimination and held-out values check."""
from scipy.linalg import block_diag
from scipy.special import softmax
from scipy.stats import chi2
import numpy as np
from check_echo_predict import ep,direct_cov
import echo_frames as ef
import echo_mixture as em


def full(groups,ir):
    t,b,y,e=ir
    i=t<=58847
    u,o,err=[np.concatenate(v) for v in zip(*groups)]
    times=np.r_[u,t]
    X,H=direct_cov(ir,times,ep.patches(*ef.PRIMARY),240)
    scale=np.r_[np.ones(len(u)),ef.disk_amplitude()[b]]
    D=np.outer(scale,scale)*np.exp(-abs(times[:,None]-times)/240)
    X=X*scale
    h=len(groups[0][0])
    assert h==79
    U=block_diag(*[np.ones((len(row[0]),1)) for row in groups],np.eye(2)[b])
    n=len(o)+sum(i)
    s=np.array([np.median(y[i&(b==k)]) for k in (0,1)])
    for r in (0,.5,1):
        Q=D.copy()
        Q[len(u):]+=r*X
        Q[:,len(u):]+=r*X.T
        Q[len(u):,len(u):]+=H
        V=.07**2*Q+np.diag(np.r_[err**2,e**2+.0001*s[b]**2])
        m=np.block([[V[:n,:n],U[:n]],[U[:n].T,np.zeros((5,5))]])
        a=np.c_[V[n:,:n],U[n:]]
        w=np.linalg.solve(m,a.T).T
        p=w[:,:n]@np.r_[o,y[i]]
        W=V[n:,n:]-w@a.T
        yield r,p,W


def test():
    ir=ef.epochs()
    t,b,y,e=ir
    test=t>58847
    erased=(t,b,np.where(test,np.nan,y),e)
    params=ep.records('dust-radii-frames')
    curves=ep.records('dust-radii-frames-flux')
    assert len(params)==88 and len(curves)==792
    for method in ('selection','profile'):
        for when in ('before','overlap'):
            groups=ef.groups(method,58847 if when=='before' else t[-1])
            assert all(len(s[0])==(11 if when=='before' else 51) for s in groups[1:])
            assert min(groups[1][0])>max(groups[0][0])
            u,Z,x,m,base,D=ef.block(groups,erased)
            assert np.isfinite(x).all() and np.isfinite(m).all()
            response=ep.transfer(ir,ep.patches(*ef.PRIMARY))[0]
            L,C=ef.components(u,ir,response,240)
            for r,p,V in full(groups,ir):
                def selected(row):
                    return row['method']==method and row['when']==when and float(row['r'])==r
                fixed=next(row for row in params if selected(row) and row['kind']=='fixed')
                _,pred,B=em.predict(x,m,Z@((L+r*C)*.07**2+np.diag(D))@Z.T)
                np.testing.assert_allclose(pred,p,atol=1e-9)
                np.testing.assert_allclose(B,V,atol=1e-9)
                z=y[test]-p
                q=z@np.linalg.solve(V,z)
                assert abs(chi2.sf(q,18)-float(fixed['tail']))<1.e-8
                assert abs(q-float(fixed['q0']))<1.e-5
                grid=next(row for row in params if selected(row) and row['kind']=='grid')
                c=list(filter(selected,curves))
                assert len(c)==18 and np.max(abs(ep.values(c,'flux')-y[test]))<1.e-12
                assert np.sum(ep.values(c,'flux')>ep.values(c,'pred'))==int(grid['above'])
                if r==1:
                    # Obtain conditional parameters and weights independently
                    # by integrating out all 5 unknown means in GLS.
                    W=block_diag(*[np.ones((len(row[0]),1)) for row in groups],np.eye(2)[b])
                    k=len(u)+sum(~test)
                    a=np.r_[np.concatenate([g[1] for g in groups]),y[~test]]
                    vals=[]
                    for tau in ep.TAUS:
                        base,cross=ef.components(u,ir,response,tau)
                        for sigma in ep.SIGMAS:
                            G=(base+cross)*sigma**2+np.diag(D)
                            A=W[:k]
                            J=np.linalg.solve(G[:k,:k],np.column_stack((A,a)))
                            T=J[:,:5]
                            normal=A.T@T
                            beta=np.linalg.solve(normal,A.T@J[:,5])
                            h=J[:,5]-T@beta
                            ell=-.5*(2*np.log(np.diag(np.linalg.cholesky(G[:k,:k]))).sum()+2*np.log(np.diag(np.linalg.cholesky(normal))).sum()+a@h)
                            vals.append((ell,W[k:]@beta+G[k:,:k]@h))
                    weights=softmax([row[0] for row in vals])
                    assert np.isfinite(weights).all() and abs(weights.sum()-1)<1.e-12
                    np.testing.assert_allclose(weights@np.array([row[1] for row in vals]),ep.values(c,'pred'),atol=1.e-9)
    print('12 independent joint systems, 288 restricted likelihoods and 4 hidden-flux checks OK')


if __name__=='__main__':
    test()
