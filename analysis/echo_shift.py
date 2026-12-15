"""Post hoc sensitivity of the J0209 extrapolation to time scale and mean shifts."""
import numpy as np
from scipy.linalg import block_diag, helmert
from scipy.special import softmax
from scipy.stats import chi2
from dust_radii import save
from echo_predict import (inputs, conditioning, patches, transfer, autocov, crosscov, score,
                          records, TAUS, SIGMAS)
from echo_forecast import epochs, forecast, CUTOFF, PRIMARY, disk_amplitude


def split(resid,V,band):
    X=np.eye(2)[band]
    inv=np.linalg.solve(V,X)
    S=np.linalg.inv(X.T@inv)
    level=S@inv.T@resid
    qlevel=level@np.linalg.solve(S,level)
    r=resid-X@level
    qshape=r@np.linalg.solve(V,r)
    return dict(change1=level[0],change2=level[1],se1=np.sqrt(S[0,0]),se2=np.sqrt(S[1,1]),
                qlevel=qlevel,qshape=qshape,plevel=chi2.sf(qlevel,2),pshape=chi2.sf(qshape,len(r)-2))


def run():
    opt=inputs()[0]
    ir=epochs()
    t,b,y,e=ir
    hist=t<=CUTOFF
    test=~hist
    p=patches(*PRIMARY)
    d=disk_amplitude()[b]
    W=transfer(ir,p)[0]
    table=records('dust-radii-driver')
    rows=[]
    for tau in TAUS:
        G=crosscov(*W,tau,t)*d[None,:]
        K=autocov(*W,tau)+G+G.T+np.outer(d,d)*np.exp(-abs(t[:,None]-t)/tau)
        X=crosscov(*W,tau,opt[0])+d[:,None]*np.exp(-abs(t[:,None]-opt[0])/tau)
        for sigma in SIGMAS:
            P,w=conditioning(opt,0.,tau,sigma)
            mean=X@w
            cov=sigma**2*(K-X@P@X.T)
            pred,V,noise=forecast(ir,mean,cov,.01)
            resid=y[test]-pred
            Q,ll=score(resid,V)
            Qcut=score(resid[:-2],V[:-2,:-2])[0]
            # Early IR contrasts only. Neither the score nor weights see any future value.
            H=block_diag(*(helmert(sum((b==j)&hist)) for j in (0,1)))
            I=np.argsort(b[hist],kind='stable')
            D=e[hist]**2+np.array([np.median(y[hist&(b==j)]) for j in b[hist]])**2*.01**2
            train=(cov[hist][:,hist]+np.diag(D))[I][:,I]
            _,early=score(H@(y[hist]-mean[hist])[I],H@train@H.T)
            optical=next(float(q['log']) for q in table if float(q['cal'])==0 and
                         float(q['tau'])==tau and float(q['sigma'])==sigma)
            row=dict(tau=tau,sigma=sigma,early=early,optical=optical,
                     q=Q,p=chi2.sf(Q,len(resid)),pcut=chi2.sf(Qcut,len(resid)-2),
                     **split(resid,V,b[test]))
            rows.append(row)
    for r,wo,w in zip(rows,softmax([x['optical'] for x in rows]),
                       softmax([x['optical']+x['early'] for x in rows])):
        r.update(wopt=wo,wfull=w)
    save('-shift',rows)
    print(next(x for x in rows if x['tau']==240 and x['sigma']==.07))
    for k in ('wopt','wfull'):
        print(k,'non-rejection weight',sum(x[k] for x in rows if x['p']>=.05))
        print('most weight',[(r['tau'],r['sigma'],round(r[k],4),round(r['p'],4))
                                  for r in sorted(rows,key=lambda r:-r[k])[:6]])


if __name__=='__main__':
    run()
