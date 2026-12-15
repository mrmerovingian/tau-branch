"""Diagnostic only: imperfect optical tracer of heating. No fit or calibration."""
from math import sqrt
import numpy as np
from scipy.linalg import block_diag, helmert
from scipy.stats import chi2
from echo_predict import (inputs,score,transfer,patches,crosscov,autocov)
from echo_forecast import TAU,SIGMA,PRIMARY,CUTOFF,epochs,disk_amplitude,forecast
from echo_update import extra
from dust_radii import save


def run():
    ir=epochs()
    t,b,y,e=ir
    post=t>CUTOFF
    flux=y[post]
    groups=[inputs()[0][:3]]+extra(max(t),'both')
    s,u,err=[np.concatenate(z) for z in zip(*groups)]
    G=block_diag(*(helmert(len(z[0])) for z in groups))
    V=np.exp(-abs(s[:,None]-s)/TAU)+np.diag((err/SIGMA)**2)
    P=G.T@np.linalg.solve(G@V@G.T,G)
    d=disk_amplitude()[b]
    W=transfer(ir,patches(*PRIMARY))[0]
    C=crosscov(*W,TAU,t)*d[None,:]
    H=autocov(*W,TAU)
    D=np.outer(d,d)*np.exp(-abs(t[:,None]-t)/TAU)
    A=crosscov(*W,TAU,s)
    B=d[:,None]*np.exp(-abs(t[:,None]-s)/TAU)
    rows=[]
    for gain in (.75,1.,1.25,1.5,2.):
        for j in range(101):
            r=j/100
            K=gain**2*H+gain*r*(C+C.T)+D
            X=gain*r*A+B
            pred,R,_=forecast(ir,X@P@u,SIGMA**2*(K-X@P@X.T),.01)
            q,ll=score(flux-pred,R)
            rows.append(dict(gain=gain,r=r,residual=sqrt(max(0,1-r*r)),q=q,
                             p=chi2.sf(q,len(pred)),log=ll))
        print(gain,[(x['r'],round(x['p'],5)) for x in rows[-101:] if x['r'] in (0,.5,.7,.8,1)])
    save('-dependence',rows)


if __name__=='__main__':
    run()
