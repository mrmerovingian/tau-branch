"""Joint GLS check of conditional mixtures, plus sharpness of the median bounds."""
from pathlib import Path
import sys
from itertools import product
from hashlib import sha256
import numpy as np
from scipy.linalg import block_diag
from scipy.special import logsumexp
from scipy.stats import multivariate_normal, norm

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'analysis'))
import peers_predict as p
import echo_predict as kernel
import peers_rise as gain

def close(a,b):
    np.testing.assert_allclose(a,b,rtol=2e-8,atol=3e-9)


def gls(op,ir,tau,s,lag,g,r):
    ot,oo,oe=op
    t,b,y,e=ir
    width=lag*np.where(b,1.2,1.)
    left,right=t-1.5*width,t-.5*width
    x=np.unique(np.r_[left,right])
    mid=(x[:-1]+x[1:])[:,None]/2
    w=((left<mid)&(mid<right))/width
    O=np.exp(-np.abs(ot[:,None]-ot)/tau)
    B=r*g*kernel.crosscov(x,w,tau,ot)
    D=g*g*kernel.autocov(x,w,tau)
    med=np.median(oo)
    base=np.array([np.median(y[(b==j)&(t<=58847)]) for j in [0,1]])[b]
    n=len(ot)+sum(t<=58847)
    K=s*s*np.block([[O,B.T],[B,D]])+np.diag(np.r_[(oe/med)**2,(e/base)**2+.0001])
    X=block_diag(np.ones((len(ot),1)),np.eye(2)[b])
    A=X[:n]
    Y=np.r_[oo/med,y/base][:n]
    P=np.linalg.inv(K[:n,:n])
    C=np.linalg.inv(A.T@P@A)
    beta=C@A.T@P@Y
    z=Y-A@beta
    B=K[n:,:n]@P
    L=X[n:]-B@A
    mu=X[n:]@beta+B@z
    V=K[n:,n:]-B@K[:n,n:]+L@C@L.T
    def ld(K):
        return 2*np.log(np.diag(np.linalg.cholesky((K+K.T)/2))).sum()
    ll=.5*(ld(A.T@A)+ld(C)-ld(K[:n,:n])-z@P@z)
    return ll,mu,V


def forecasts():
    op=p.load('peers-optical')
    assert len(op)==5756 and max(float(r['mjd']) for r in op)<=58847
    members={r['id'] for r in p.load('echo-peers') if r['group']=='peer'}
    cases=list(product(p.TAUS,p.SIGMAS,p.LAGS,p.GAINS))
    for pre,tab,expected in [('',p.load('echo-peers-epochs'),(28,22,14,2,5)),
                             ('abc-',list(p.expanded()),(37,29,18,3,5))]:
        results=p.load('peers-'+pre+'predict')
        curves=p.load('peers-'+pre+'curves')
        ids=[r['id'] for r in results if float(r['r'])==1]
        valid=[r['id'] for r in p.load('peers-rise') if r['mode']==('abc' if pre else 'primary') and int(r['ok'])]
        assert ids==valid and len(results)==3*len(ids)
        assert len(curves)==sum(int(row['n']) for row in results)
        for i in ids:
            a,c=p.series(i,op,tab)
            t,b,y,e=c
            late=t>58847
            # Deliberately never provide the later flux to the predictor.
            model,base=p.predict(a,(t,b,np.where(late,np.nan,y),e))
            f=y[late]/base[b[late]]
            previous=None
            for r in p.RHO:
                table=[u for u in results if u['id']==i and float(u['r'])==r]
                assert len(table)==1
                row=table[0]
                data=[u for u in curves if u['id']==i and float(u['r'])==r]
                assert len(data)==len(f)==int(row['n'])
                if i in ('1716222','4136284','2024309','1008471','4065339'):
                    for j in [0,23,47,67,113,143]:
                        for z,k in zip(model[r][j],gls(a,c,*cases[j],r)):
                            close(z,k)
                ll,M,V=[np.array(z) for z in zip(*model[r])]
                assert len(ll)==144
                w=np.exp(ll-logsumexp(ll))
                m=w@M
                A=M-m
                S=np.einsum('k,kij->ij',w,V)+A.T@(w[:,None]*A)
                lm=logsumexp(ll+[multivariate_normal.logpdf(f,u,v) for u,v in zip(M,V)])-logsumexp(ll)
                if previous is None:
                    previous=lm
                g=np.mean(f-m)
                normal=norm(M.mean(axis=1),np.sqrt(V.mean(axis=(1,2))))
                tail=w@(normal.cdf(m.mean()-abs(g))+normal.sf(m.mean()+abs(g)))
                close([lm,lm-previous,g,np.sqrt(S.mean()),tail],
                      [float(row[k]) for k in ('log','diff','excess','sd','tail')])
                assert int(row['above'])==sum(f>m)
                close([[float(u[k]) for k in ('flux','mean','sd')] for u in data],
                      np.column_stack((f,m,np.sqrt(S.diagonal())))*base[b[late],None])
        peers=lambda r:[u for u in results if u['id'] in members and float(u['r'])==r]
        n=lambda r:sum(float(u['diff'])>0 for u in peers(r))
        target=float(results[2]['tail'])
        assert (len(peers(1)),n(.5),n(1),sum(float(u['tail'])<=target for u in peers(1)),
                sum(float(u['tail'])<.05 for u in peers(1)))==expected
        print('GLS, withheld flux and score checks',pre or 'primary',len(results))


def ranks():
    for path,checksum in [('notes/peers-protocol.md','f6db44458f1a5cc50b176a6cb2fe02fbd53444cfe0929c1392f0d22d58aaa43f'),
                          ('data/echo-peers.csv','a9662c601f169ddd1eecb5e949115d285bca33b79673d70a01296eefa68d8984')]:
        assert sha256((ROOT/path).read_bytes()).hexdigest()==checksum
    data=p.load('peers-rise')
    assert len(data)==184
    for s in p.load('peers-summary'):
        values=gain.collect(p.load('echo-peers'),p.load('echo-peers-visits'),p.load('echo-peers-epochs'),s['mode'])
        assert [{k:str(v) for k,v in r.items()} for r in values]==[v for v in data if v['mode']==s['mode']]
        assert {k:str(v) for k,v in gain.stats(values).items()}==s
        assert s['possible']==('7' if s['mode']=='abc' else '12')
        assert s['guaranteed']==('2' if s['mode']=='abc' else '0')
    early=[(2.,4.),(3.,1.),(4.,6.)]
    late=[(5.,5.),(1.,2.),(8.,2.)]
    for n,m in product(range(3,6),repeat=2):
        def evaluate(extra):
            x=early+[(u,u) for u in extra[:n-3]]
            y=late+[(u,u) for u in extra[n-3:]]
            return min(np.median(y,axis=0)/np.median(x,axis=0))-1
        g=[evaluate(v) for v in product([0,20],repeat=n+m-6)]
        close(gain.bounds(early,late,n,m),(min(g),max(g)))
    print('protocol, ranks, extreme completions OK')


if __name__=='__main__':
    ranks()
    forecasts()
