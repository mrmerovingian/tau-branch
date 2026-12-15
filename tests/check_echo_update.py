"""Independent joint fit with one nuisance mean per catalogue and per IR band."""
from pathlib import Path
import sys
import numpy as np
from scipy.stats import chi2
from scipy.linalg import block_diag
from check_echo_predict import direct_cov
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'analysis'))
from echo_predict import inputs,records,patches,values
from echo_forecast import CUTOFF,epochs,disk_amplitude,PRIMARY
from echo_update import extra


def full(kind,cut,scale):
    groups=[inputs()[0][:3]]+extra(cut,kind,scale)
    t,opt,sig=map(np.concatenate,zip(*groups))
    s,b,y,e=epochs()
    past=s<=CUTOFF
    n=len(t)+sum(past)
    no=len(opt)
    A=block_diag(*[np.ones((len(g[0]),1)) for g in groups],np.eye(2)[b])
    C=np.exp(-abs(t[:,None]-t)/240)
    W=C*.07**2+np.diag(sig**2)
    def qopt(values,num):
        X=A[:num,:len(groups)]
        X=X[:,X.sum(axis=0)>0]
        B=np.c_[X,values]
        K=B.T@np.linalg.solve(W[:num,:num],B)
        return K[-1,-1]-K[-1,:-1]@np.linalg.solve(K[:-1,:-1],K[:-1,-1])
    qextra=qopt(opt,no)-qopt(opt[:79],79)
    p=patches(*PRIMARY)
    XC,H=direct_cov((s,b),np.r_[t,s],p,240)
    amp=disk_amplitude()[b]
    A1,MX=XC[:,:no],XC[:,no:]*amp[None,:]
    S=np.exp(-abs(s[:,None]-s)/240)*np.outer(amp,amp)
    B=np.exp(-abs(s[:,None]-t)/240)*amp[:,None]
    med=np.array([np.median(y[past&(b==j)]) for j in b])
    def solve(g,r):
        # Independent common and latent OU contributions, with the disc tracing optical.
        X=(B+r*g*A1)*.07**2
        K=(g*g*H+S+r*g*(MX+MX.T))*.07**2+np.diag(e*e+(.01*med)**2)
        V=np.block([[W,X.T],[X,K]])
        rhs=np.c_[V[n:,:n],A[n:]]
        M=np.block([[V[:n,:n],A[:n]],[A[:n].T,np.zeros((A.shape[1],A.shape[1]))]])
        coef=np.linalg.solve(M,rhs.T).T
        pred=coef[:,:n]@np.r_[opt,y[past]]
        cov=V[n:,n:]-coef@rhs.T
        resid=y[~past]-pred
        return pred,np.sqrt(np.diag(cov)),resid@np.linalg.solve(cov,resid)
    return solve,qextra


def test():
    rows=records('dust-radii-update')
    flux=records('dust-radii-update-flux')
    dep=records('dust-radii-dependence')
    assert (len(rows),len(flux),len(dep))==(10,180,505)
    for r in rows+dep:
        assert abs(chi2.sf(float(r['q']),18)-float(r['p']))<1e-11
    for i,r in enumerate(rows):
        if r['kind']!='both' or float(r['scale'])!=1:
            continue
        fn,qextra=full('both',float(r['cut']),1.)
        assert abs(qextra-float(r['oq']))<1e-8
        pred,sd,q=fn(1,1)
        assert abs(q-float(r['q']))<1e-5
        u=flux[i*18:(i+1)*18]
        assert max(abs(pred-values(u,'pred')))<1e-8 and max(abs(sd-values(u,'sd')))<1e-8
        if float(r['cut'])>58847:
            for h in dep:
                if float(h['r']) in (0.,.5,.75,1.):
                    assert abs(fn(float(h['gain']),float(h['r']))[2]-float(h['q']))<1e-5
    print('Independent ZTF/IR stacked system, 20 covariance scenarios and 515 chi-square tails OK')


if __name__=='__main__':
    test()
