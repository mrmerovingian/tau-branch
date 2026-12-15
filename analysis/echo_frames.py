"""Post hoc J0209 echo diagnostic with unbiased-by-detection frame selection.
Aperture and stellar profile measurements are alternatives on the same pixels.
"""
import numpy as np
from scipy.linalg import block_diag, helmert
from scipy.special import logsumexp, softmax, ndtr
from scipy.stats import chi2
from echo_forecast import epochs, PRIMARY, CUTOFF, disk_amplitude
from echo_predict import (inputs, patches, records, values, score, transfer,
                          autocov, crosscov, TAUS, SIGMAS)
from echo_mixture import setup, predict, project, imhof
from dust_radii import save


def groups(method,end):
    out=[inputs()[0][:3]]
    raw=records('j0209-'+method)
    for b in 'gr':
        rows=[r for r in raw if r['band']==b and 58430<=float(r['mjd'])<=end]
        t,y,e=(values(rows,k) for k in ('mjd','flux','err'))
        base=np.median(y[t<=CUTOFF])
        out.append((t,y/base-1,np.hypot(e/base,.03)))
    return out


def block(groups,ir):
    u,o,err=(np.concatenate(v) for v in zip(*groups))
    G=block_diag(*(helmert(len(z[0])) for z in groups))
    # Reuse the IR part of the contrast basis, inserting two extra optical levels.
    _,lev,Z0,base,D,E=setup((*groups[0],None),ir)
    n=len(groups[0][0])
    Z=block_diag(G,Z0[n-1:,n:])
    v=np.r_[o,ir[2][ir[0]<=CUTOFF],np.zeros(len(lev))]
    return u,Z,(Z@v)[:-len(lev)],lev,base,np.r_[err**2,D[n:]+.0001*E[n:]]


def components(u,ir,W,tau):
    t,b=ir[:2]
    d=disk_amplitude()[b]
    mat=autocov(*W,tau)
    X=crosscov(*W,tau,u)
    s=np.r_[u,t]
    scale=np.r_[np.ones(len(u)),d]
    base=np.exp(-abs(s[:,None]-s)/tau)*np.outer(scale,scale)
    base[len(u):,len(u):]+=mat
    C=crosscov(*W,tau,t)*d[None,:]
    cross=np.zeros_like(base)
    cross[len(u):,:len(u)]=X
    cross[len(u):,len(u):]=C
    return base,cross+cross.T


def evaluate(ir,method,when,corrs):
    t,b,y,e=ir
    test=t>CUTOFF
    flux=y[test]
    extra=groups(method,max(t) if when=='overlap' else CUTOFF)
    u,Z,x,m,base,D=block(extra,ir)
    noise=(Z*D)@Z.T
    W=transfer(ir,patches(*PRIMARY))[0]
    out={r:[] for r in corrs}
    for tau in TAUS:
        K,A=components(u,ir,W,tau)
        B=Z@K@Z.T
        C=Z@A@Z.T
        for r in corrs:
            for sigma in SIGMAS:
                early,pred,V=predict(x,m,noise+sigma*sigma*(B+r*C))
                q,ll=score(flux-pred,V)
                out[r].append((tau,sigma,early,pred,V,q,ll))
    rows=[]
    points=[]
    a=1/(len(flux)*base[b[test]])
    for r,series in out.items():
        fixed=next(j for j,v in enumerate(series) if v[:2]==(240,.07))
        _,_,_,m0,R,q0,lf=series[fixed]
        ll=np.array([v[2] for v in series])
        pred=np.array([v[3] for v in series])
        V=np.array([v[4] for v in series])
        weights=softmax(ll)
        logpdf=logsumexp(ll+np.array([v[6] for v in series]))-logsumexp(ll)
        mixture=weights@pred
        cov=np.einsum('k,kij->ij',weights,V)+((pred-mixture).T*weights)@(pred-mixture)
        p=weights@np.array([imhof(q0,*project(z,H,m0,R)) for z,H in zip(pred,V)])
        mu=(pred-mixture)@a
        sd=np.sqrt(a@V@a)
        e0=abs(a@(flux-mixture))
        level=weights@(ndtr((mu-e0)/sd)+ndtr((-mu-e0)/sd))
        for kind,yhat,var,log,tail in [('fixed',m0,R,lf,chi2.sf(q0,18)),('grid',mixture,cov,logpdf,p)]:
            rows.append(dict(method=method,when=when,r=r,kind=kind,extra=len(u)-79,
                q0=q0,tail=tail,score=log,above=int(sum(flux>yhat)),excess=a@(flux-yhat),
                spread=np.sqrt(a@var@a),level=level if kind=='grid' else 2*ndtr(-abs(a@(flux-m0))/np.sqrt(a@R@a))))
            if kind=='grid':
                for j,(day,band) in enumerate(zip(t[test],b[test])):
                    points.append(dict(method=method,when=when,r=r,mjd=day,band=band+1,
                                  flux=flux[j],pred=yhat[j],sd=var[j,j]**.5))
    for v in rows:
        v['difference']=v['score']-next(w['score'] for w in rows if w['r']==0 and w['kind']==v['kind'])
        if v['r'] in (0,.5,1) and v['kind']=='grid':
            print(method,when,v['r'],v['above'],'Q-tail %.5g, change %.3f, level %.4g, log %.5g'%(
                v['tail'],v['excess'],v['level'],v['difference']),flush=True)
    return rows,points


if __name__=='__main__':
    rows=[]
    points=[]
    for method in ('profile','selection'):
        for when in ('before','overlap'):
            s,v=evaluate(epochs(),method,when,np.arange(11)/10)
            rows+=s
            points+=v
    save('-frames',rows)
    save('-frames-flux',points)
