"""Post hoc check with ZTF detections and separate unknown levels per object id."""
from collections import defaultdict
from statistics import median
import numpy as np
from scipy.linalg import block_diag, helmert
from scipy.stats import chi2
from dust_radii import save,records
from echo_predict import inputs, patches, score
from echo_forecast import CUTOFF, PRIMARY, TAU, SIGMA, epochs, kernels, forecast


def extra(cut,kind,scale=1.):
    rows=records('j0209-ztf')
    buckets=defaultdict(list)
    for r in rows:
        t=float(r['mjd'])
        if t<58430 or t>cut or (kind in ('r','g') and r['band']!=kind):
            continue
        if kind=='deep' and float(r['limitmag'])<{'r':20.9,'g':21.4}[r['band']]:
            continue
        buckets[r['oid'],int(t)].append(r)
    grouped=defaultdict(list)
    for (oid,_),rr in sorted(buckets.items()):
        t,z,e=(np.array([float(r[k]) for r in rr]) for k in ('mjd','flux','err'))
        grouped[oid].append((t.mean(),z.mean(),np.linalg.norm(e)/len(rr)))
    result=[]
    for a in grouped.values():
        dates=[q[1] for q in a if q[0]<=CUTOFF]
        if len(dates)<3:
            continue
        m=median(dates)
        t,z,e=np.array(a).T
        result.append((t,(z/m-1)/scale,np.hypot(e/m,.03)/scale))
    return result


def solve(kind,cut,scale=1.):
    ir=epochs()
    t,b,y,e=ir
    old=inputs()[0][:3]
    groups=[old]+extra(cut,kind,scale)
    s,u,err=[np.concatenate(z) for z in zip(*groups)]
    G=block_diag(*(helmert(len(z[0])) for z in groups))
    cov=np.exp(-abs(s[:,None]-s)/TAU)+np.diag((err/SIGMA)**2)
    projected=G@cov@G.T
    prec=G.T@np.linalg.solve(projected,G)
    sig=SIGMA**2
    k=len(old[0])-1
    C=projected[:k,:k]
    A=projected[k:,:k]
    yopt=G@u
    oq=score(yopt[k:]-A@np.linalg.solve(C,yopt[:k]),
             sig*(projected[k:,k:]-A@np.linalg.solve(C,A.T)))[0]
    K,X=kernels((s,),ir,patches(*PRIMARY))['echo']
    post=t>CUTOFF
    pred,V,D=forecast(ir,X@prec@u,SIGMA**2*(K-X@prec@X.T),.01)
    residual=y[post]-pred
    q,ll=score(residual,V)
    row=dict(kind=kind,cut=cut,scale=scale,extra=len(s)-len(old[0]),dof=len(projected)-k,oq=oq,op=chi2.sf(oq,len(projected)-k),q=q,p=chi2.sf(q,len(pred)),log=ll,
             above=int((residual>0).sum()),mean1=pred[b[post]==0].mean(),mean2=pred[b[post]==1].mean())
    return row,pred,V


def main():
    rows,curves=[],[]
    t,b,y,_=epochs()
    post=t>CUTOFF
    for cut in (CUTOFF,max(t)):
        for kind in ('g','r','both','deep'):
            for scale in ((1.,.5) if kind=='both' else (1.,)):
                row,pred,V=solve(kind,cut,scale)
                print(kind,round(cut),scale,row['extra'],*(round(row[k],5) for k in ('q','p','mean1','mean2')),row['above'])
                rows.append(row)
                for day,j,f,u,var in zip(t[post],b[post],y[post],pred,V.diagonal()):
                    curves.append(dict(kind=kind,cut=cut,scale=scale,mjd=day,band=j+1,flux=f,pred=u,sd=np.sqrt(var)))
    save('-update',rows)
    save('-update-flux',curves)


if __name__=='__main__':
    main()
