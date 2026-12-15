"""Retrospective predictions on LS DR11 with fixed effects for scan parity.
Keep the observer-frame kernel grid, optical series and fixed controls of 0.44.
"""
import numpy as np
from scipy.linalg import helmert
from scipy.special import softmax,logsumexp,ndtr
from peers_predict import load,save,prior,RHO,CUT,score

CASES=('constant','season','wide')


def design(i,cloud,op,mode):
    data=sorted([r for r in cloud if r['id']==i and int(r['use'])],
                key=lambda u:(int(u['epoch']),u['band']))
    def arr(k):
        return np.array([float(v[k]) for v in data])
    def opt(k):
        return np.array([float(v[k]) for v in op if v['id']==i])
    t=arr('mjd')
    early=arr('late')==0
    b=np.array([int(v['band'][-1])-1 for v in data])
    g=b if mode=='constant' else b+2*arr('season').astype(int)
    assert np.all(early==(t<=CUT)) and np.all(np.diff(arr('late'))>=0)
    base=np.array([np.median(arr('flux')[early&(b==j)]) for j in range(2)])
    assert np.all(base>0)
    scale=base[b]
    noise=(arr('err')/scale)**2+(.05 if mode=='wide' else .01)**2
    old=opt('flux')
    return (opt('mjd'),old/np.median(old)-1,opt('err')/np.median(old)),(t,b,g,scale,noise,arr('flux')/scale)


def contrasts(g,n):
    rows=[]
    C=np.eye(len(g))[n:]
    for group in np.unique(g):
        I=np.eye(len(g))[:n][g[:n]==group]
        assert len(I)>=2
        rows.extend(helmert(len(I))@I)
        C[g[n:]==group]-=I.mean(axis=0)
    return np.vstack((rows,C)),len(rows)


def mixture(op,t,b,g,noise,train):
    Z,k=contrasts(g,len(train))
    x=Z[:k,:len(train)]@train
    offset=-Z[k:,:len(train)]@train
    N=(Z*noise)@Z.T
    out={u:[] for u in RHO}
    for r,ll,m,K in prior(*op,t,b):
        A=Z@K@Z.T+N
        L=np.linalg.cholesky((A+A.T)/2)
        v=Z@m
        d=np.linalg.solve(L[:k,:k],x-v[:k])
        log=ll-.5*d@d-np.log(L.diagonal()[:k]).sum()
        mu=offset+v[k:]+L[k:,:k]@d
        V=L[k:,k:]@L[k:,k:].T
        out[r].append((log,mu,V))
    return out


def assess(i,op,ir,mode):
    t,b,g,scale,noise,y=ir
    n=sum(t<=CUT)
    kernels=mixture(op,t,b,g,noise,y[:n])
    target=y[n:]
    results=[]
    curves=[]
    for r in RHO:
        logs,M,V=map(np.array,zip(*kernels[r]))
        weights=softmax(logs)
        mu=weights@M
        var=weights@(V.diagonal(axis1=1,axis2=2)+(M-mu)**2)
        scoremix=logsumexp(logs+[score(target-u,H)[1] for u,H in zip(M,V)])-logsumexp(logs)
        if r==0:
            ref=scoremix
        residual=(target-mu).mean()
        z=abs(residual)
        sd=np.sqrt(V.mean(axis=(1,2)))
        shift=M.mean(axis=1)-mu.mean()
        prob=weights@(ndtr((shift-z)/sd)+ndtr((-z-shift)/sd))
        results.append(dict(mode=mode,id=i,r=r,early=n//2,late=len(target)//2,
                            above=int(sum(target>mu)),excess=residual,tail=prob,diff=scoremix-ref))
        if r==1:
            for j in range(len(target)):
                k=n+j
                curves.append(dict(mode=mode,id=i,mjd=t[k],band='W'+str(1+b[k]),
                                   flux=target[j]*scale[k],mean=mu[j]*scale[k],
                                   sd=np.sqrt(var[j])*scale[k]))
    return results,curves


def run():
    obs=load('peers-forced')
    op=load('peers-optical')
    rows=[]
    points=[]
    for mode in CASES:
        results=[]
        for o in load('echo-peers'):
            i=o['id']
            if o['group']=='six':
                continue
            a,b=assess(i,*design(i,obs,op,mode),mode)
            results+=a
            points+=b
            if i in ('1716222','25819'):
                print(mode,i,[(round(x['diff'],3),round(x['excess'],4),x['above'],round(x['tail'],6)) for x in a],flush=True)
        rows+=results
        for r in (.5,1.):
            target=next(t for t in results if t['id']=='1716222' and t['r']==r)
            other=[t for t in results if t['id']!='1716222' and t['r']==r]
            print(mode,r,len(other),'wins',sum(t['diff']>0 for t in other),
                  'sum',round(sum(t['diff'] for t in other),3),
                  'tails(0.05)',sum(t['tail']<.05 for t in other),
                  'rarer',sum(t['tail']<target['tail'] for t in other),
                  'all_up',sum(t['above']==2*t['late'] for t in other),flush=True)
    save('season',rows)
    save('season-curves',points)


if __name__=='__main__':
    run()
