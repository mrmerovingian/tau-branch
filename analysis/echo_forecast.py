"""Late WISE test following the locked protocol at notes/echo-forecast.md."""
import numpy as np
from scipy.linalg import cho_factor,cho_solve
from scipy.stats import chi2
from dust_radii import save
from echo_predict import (inputs, records, values, patches, transfer, autocov, crosscov,
                          conditioning, score, ID)

CUTOFF=58847
PRIMARY=('Rakshit','jav',1,10)
TAU=240
SIGMA=.07
FLOORS=(.01,0.,.02)


def epochs():
    raw=records('j0209-late')
    groups=[]
    for band in ('W1','W2'):
        for r in raw:
            if r['band']==band:
                groups.append((float(r['mjd']),int(band[1])-1,float(r['flux']),float(r['err'])))
    t,b,z,e=map(np.array,zip(*sorted(groups)))
    assert all(e>0) and np.all(np.bincount(b[t<CUTOFF])>1)
    return t,b,z,e


def disk_amplitude():
    rows=records('echo-six-flux')
    return np.array([np.median([float(r['raw'])-float(r['adc']) for r in rows
                      if r['id']==ID and r['band']==band]) for band in ('W1','W2')])


def kernels(opt,ir,p):
    # Dust plus the instantaneous disc proxy in both photometric bands.
    t,b=ir[:2]
    disc=disk_amplitude()[b]
    W=transfer(ir,p)[0]
    xy=crosscov(*W,TAU,t)*disc[None,:]
    K=autocov(*W,TAU)+xy+xy.T+np.outer(disc,disc)*np.exp(-abs(t[:,None]-t)/TAU)
    X=crosscov(*W,TAU,opt[0])+disc[:,None]*np.exp(-abs(t[:,None]-opt[0])/TAU)
    gain=disc+p[:,2:].sum(axis=0)[b]
    Ki=np.outer(gain,gain)*np.exp(-abs(t[:,None]-t)/TAU)
    Xi=gain[:,None]*np.exp(-abs(t[:,None]-opt[0])/TAU)
    return {'echo':(K,X),'instant':(Ki,Xi),'independent':(K,X*0),'flat':(K*0,X*0)}


def forecast(ir,mean,cov,floor):
    t,b,z,e=ir
    train=t<=CUTOFF
    post=~train
    X=np.eye(2)[b]
    scales=np.array([np.median(z[(b==k)&train]) for k in (0,1)])
    D=e*e+(floor*scales[b])**2
    V=cov+np.diag(D)
    F=cho_factor(V[train][:,train])
    A=V[post][:,train]
    U=X[train]
    fit=cho_solve(F,U)
    B=np.linalg.inv(U.T@fit)
    beta=B@fit.T@(z[train]-mean[train])
    J=X[post]-A@fit
    pred=mean[post]+J@beta+A@cho_solve(F,z[train]-mean[train])
    err=V[post][:,post]-A@cho_solve(F,A.T)+J@B@J.T
    return pred,err,D[post]


def run():
    opt=inputs()[0]
    ir=epochs()
    test=ir[0]>CUTOFF
    t,b,z,e=(v[test] for v in ir)
    summary,lines=[],[]
    for m in records('dust-radii-predict'):
        if m['law']!='fit':
            continue
        key=(m['origin'],m['mode'],int(m['mix']),int(m['angle']))
        p=patches(*key)
        P,Py=conditioning(opt,0.,TAU,SIGMA)
        models=kernels(opt,ir,p)
        for floor in FLOORS:
            scores={}
            for label,(K,X) in models.items():
                pred,V,D=forecast(ir,X@Py,SIGMA**2*(K-X@P@X.T),floor)
                q,log=score(z-pred,V)
                scores[label]=log
                if label=='echo':
                    row=dict(origin=key[0],mode=key[1],mix=key[2],angle=key[3],
                             floor=floor,n=len(z),q=q,p=chi2.sf(q,len(z)),
                             rmse1=np.mean((z[b==0]-pred[b==0])**2)**.5,
                             rmse2=np.mean((z[b==1]-pred[b==1])**2)**.5)
                    for j in range(len(z)):
                        lines.append(dict(origin=key[0],mode=key[1],mix=key[2],angle=key[3],
                                    floor=floor,band=b[j]+1,mjd=t[j],flux=z[j],err=e[j],pred=pred[j],
                                    obs_sd=D[j]**.5,sd=V[j,j]**.5,latent=max(0.,V[j,j]-D[j])**.5))
            for label in ('flat','independent','instant'):
                row[label]=scores['echo']-scores[label]
            if key==PRIMARY:
                print('Primary',row)
            summary.append(row)
    save('-future',summary)
    save('-future-flux',lines)


if __name__=='__main__':
    run()
