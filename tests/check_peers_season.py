"""Direct optical plus IR GLS validation with fixed additive season effects."""
from pathlib import Path
import sys
from itertools import product
import numpy as np
from scipy.linalg import block_diag
from scipy.special import logsumexp,softmax
from scipy.stats import multivariate_normal,norm

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'analysis'))
import peers_predict as p
import peers_season as s
import echo_predict as k


def close(a,b):
    np.testing.assert_allclose(a,b,rtol=4.e-8,atol=2.e-8)


def gls(o,v,tau,sigma,lag,gain,r):
    a,y,err=o
    t,b,group,scale,noise,f=v
    m=len(a)+sum(t<=p.CUT)
    widths=lag*np.where(b==0,1.,1.2)
    left=t-1.5*widths
    right=t-.5*widths
    grid=np.unique(np.r_[left,right])
    mid=(grid[1:]+grid[:-1])[:,None]/2
    w=((mid<right)&(mid>left))/widths
    O=np.exp(-np.abs(a[:,None]-a)/tau)
    D=gain**2*k.autocov(grid,w,tau)
    X=gain*r*k.crosscov(grid,w,tau,a)
    K=sigma**2*np.block([[O,X.T],[X,D]])+np.diag(np.r_[err**2,noise])
    A=block_diag(np.ones((len(a),1)),np.eye(1+group.max())[group])
    B=A[:m]
    Y=np.r_[y,f][:m]
    P=np.linalg.inv(K[:m,:m])
    S=np.linalg.inv(B.T@P@B)
    beta=S@B.T@P@Y
    z=Y-B@beta
    pred=K[m:,:m]@P
    L=A[m:]-pred@B
    def ld(R):
        return 2*np.log(np.linalg.cholesky((R+R.T)/2).diagonal()).sum()
    return (.5*(ld(B.T@B)+ld(S)-ld(K[:m,:m])-z@P@z),
            A[m:]@beta+pred@z,K[m:,m:]-pred@K[:m,m:]+L@S@L.T)


def main():
    obs=p.load('peers-forced')
    op=p.load('peers-optical')
    result=p.load('peers-season')
    curves=p.load('peers-season-curves')
    cases=list(product(p.TAUS,p.SIGMAS,p.LAGS,p.GAINS))
    ids=[x['id'] for x in p.load('echo-peers') if x['group']!='six']
    assert len(result)==369 and len(curves)==2208
    for mode in s.CASES:
        for i in ids:
            a,v=s.design(i,obs,op,mode)
            t,b,g,scale,noise,y=v
            n=sum(t<=58847)
            assert n>=16 and len(t)-n>=10
            assert np.all(b[::2]==0) and np.all(b[1::2]==1)
            Z,j=s.contrasts(g,n)
            close(Z@np.eye(1+g.max())[g],0)
            close(Z[:j]@Z[:j].T,np.eye(j))
            model=s.mixture(a,t,b,g,noise,y[:n])
            for r in p.RHO:
                rows=[u for u in result if u['mode']==mode and u['id']==i and float(u['r'])==r]
                assert len(rows)==1
                row=rows[0]
                if i in ('1716222','25819','2024309','249227'):
                    for h in (0,47,112,143):
                        for x,z in zip(model[r][h],gls(a,v,*cases[h],r)):
                            close(x,z)
                log,M,V=map(np.array,zip(*model[r]))
                w=softmax(log)
                mu=w@M
                target=y[n:]
                raw=logsumexp(log+[multivariate_normal.logpdf(target,u,c) for u,c in zip(M,V)])-logsumexp(log)
                if r==0:
                    zero=raw
                excess=(target-mu).mean()
                dist=norm(M.mean(axis=1),np.sqrt(V.mean(axis=(1,2))))
                tail=w@(dist.cdf(mu.mean()-abs(excess))+dist.sf(mu.mean()+abs(excess)))
                close([excess,tail,raw-zero],[float(row[x]) for x in ('excess','tail','diff')])
                assert int(row['above'])==sum(target>mu)
                if r==1:
                    C=[u for u in curves if u['id']==i and u['mode']==mode]
                    sd=np.sqrt(np.einsum('i,ijk->jk',w,V).diagonal()+((w*(M-mu).T)@(M-mu)).diagonal())
                    close([[float(q[k]) for k in ('flux','mean','sd')] for q in C],
                          np.column_stack([target,mu,sd])*scale[n:,None])
                    close([float(q['mjd']) for q in C],t[n:])
        print(mode,len(ids),'objects, GLS and mixtures verified')


if __name__=='__main__':
    main()
