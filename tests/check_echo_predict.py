"""Closed form rectangle integrals versus the OU sweep, and independent contrasts."""
from pathlib import Path
import sys
import numpy as np
from scipy.linalg import block_diag, helmert

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'analysis'))
import echo_predict as ep


def direct_cov(ir,opt,p,tau,sign=-1):
    # Direct four-term primitive, independent of the event representation.
    d,b=ir[:2]
    a=np.minimum(sign*p[:,0],sign*p[:,1])
    h=p[:,1]-p[:,0]
    m=p[:,2:].T
    X=np.zeros((len(d),len(opt)))
    A=(d[:,None]-opt[None,:])/tau
    J=lambda u: -np.expm1(-np.abs(u))*np.sign(u)
    for lo,size,y in zip(a,h,m.T):
        X+=tau/size*(J(A+(lo+size)/tau)-J(A+lo/tau))*y[b,None]
    B=(a[:,None]-a[None,:])/tau
    x,y=h[:,None]/tau,h[None,:]/tau
    F=lambda v: np.abs(v)+np.expm1(-np.abs(v))
    C=np.zeros((len(d),len(d)))
    for i,t in enumerate(d):
        for j in range(i+1):
            P=B+(t-d[j])/tau
            integral=(F(P+x)-F(P+x-y)-F(P)+F(P-y))/(x*y)
            C[j,i]=C[i,j]=m[b[i]]@integral@m[b[j]]
    return X,C


def block_condition(opt,X,K,cal,tau,sigma):
    t,o,e,survey=opt
    H=helmert(len(t))
    V=sigma**2*np.exp(-abs(t[:,None]-t)/tau)+np.diag(e**2)+cal**2*(survey[:,None]==survey)
    M=sigma**2*X@H.T@np.linalg.inv(H@V@H.T)
    return M@(H@o),sigma**2*(K-M@H@X.T)


def test():
    opt,ir=ep.inputs()
    table=ep.records('dust-radii-predict')
    curves=ep.records('dust-radii-curves')
    assert len(table)==108 and len(curves)==3348
    for cal in (0.,.03):
        best=max((q for q in ep.records('dust-radii-driver') if float(q['cal'])==cal),key=lambda q:float(q['log']))
        assert best['tau']=='240' and best['sigma']=='0.07'
    # Verify the continuous rectangle integral in both time directions,
    # with different widths and with independent optical contrasts.
    for origin,mode,angle,law,cal in [('Rakshit','jav',10,'fit',0.),
                                      ('Mandal','adc',0,'survey',.03)]:
        p=ep.patches(origin,mode,1,angle)
        forward,reverse=ep.transfer(ir,p)
        filt=lambda z:z['origin']==origin and z['mode']==mode and z['law']==law and int(z['angle'])==angle and z['mix']=='1'
        row=next(filter(filt,table))
        lines=list(filter(filt,curves))
        logs=[]
        for direction,W in ((-1,forward),(1,reverse)):
            t=240
            X,C=direct_cov(ir,opt[0],p,t,direction)
            assert np.max(abs(X-ep.crosscov(*W,t,opt[0])))<2e-10
            assert np.max(abs(C-ep.autocov(*W,t)))<3e-9
            mean,cov=block_condition(opt,X,C,cal,t,.07)
            # Differences from one reading per band rather than Helmert contrasts.
            diff=lambda n:np.c_[np.eye(n-1),-np.ones(n-1)]
            H=block_diag(diff(15),diff(16))
            V=H@(cov+np.diag(ir[3]**2))@H.T
            y=H@(ir[2]-mean)
            q=y@np.linalg.solve(V,y)
            logs.append(-.5*(q+np.linalg.slogdet(V)[1]))
            if direction==-1:
                assert abs(float(row['q'])-q)<1e-6
                P=block_diag(*(np.eye(n)-np.ones((n,n))/n for n in (15,16)))
                for key,expected in [('observed',P@ir[2]),('pred',P@mean),
                      ('sigma',np.sqrt(np.diag(P@cov@P))),('error',np.sqrt(np.diag(P@np.diag(ir[3]**2)@P)))]:
                    assert np.max(abs(ep.values(lines,key)-expected))<1e-8
        assert abs(logs[0]-logs[1]-float(row['versus_reverse']))<1e-6
    for k,r in enumerate(table):
        group=curves[31*k:31*k+31]
        assert all(all(q[t]==r[t] for t in ('origin','mode','mix','angle','law')) for q in group)
        assert 0<float(r['known'])<1 and 0<float(r['tail'])<1
        for band in ('1','2'):
            assert abs(sum(float(j['pred']) for j in group if j['band']==band))<1.e-12
    print('108 scenarios, 3348 values, independent box integrals, reverse times and projected residuals OK')


if __name__=='__main__':
    test()
