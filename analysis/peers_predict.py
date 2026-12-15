"""One frozen prediction law for the J0209 comparison group, in observer days.
See notes/peers-protocol.md. No individual dust maps or published delays.
"""
import csv
import sys
import tarfile
from hashlib import sha256
from io import BytesIO
from pathlib import Path
import numpy as np
from scipy.linalg import block_diag, helmert, cho_factor, cho_solve
from scipy.special import softmax, logsumexp, ndtr
from echo_optical import URL, CHECK
from echo_predict import score

ROOT=Path(__file__).resolve().parents[1]
DATA=ROOT/'data'
CUT=58847
RHO=(0.,.5,1.)
TAUS=(60,240,960,3840)
SIGMAS=(.035,.07,.14,.28)
LAGS=(45,180,720)
GAINS=(.5,1.,2.)


def load(key):
    with (DATA/(key+'.csv')).open() as f:
        return list(csv.DictReader(f))


def save(key,rows):
    with (DATA/('peers-'+key+'.csv')).open('w',newline='') as f:
        w=csv.DictWriter(f,list(rows[0]),lineterminator='\n')
        w.writeheader()
        w.writerows(rows)
    print(key,len(rows),flush=True)


def extract(path):
    if path=='--fetch':
        from urllib.request import urlopen
        with urlopen(URL,timeout=100) as f:
            payload=f.read()
    else:
        payload=Path(path).read_bytes()
    assert sha256(payload).hexdigest()==CHECK
    sample=load('echo-peers')
    ids=[r['id'] for r in sample]
    with tarfile.open(fileobj=BytesIO(payload),mode='r:gz') as f:
        lines=f.extractfile('datafile3a.txt').read().decode('ascii').splitlines()[16:]
    rows=[]
    for line in lines:
        fields=line.split()
        if fields[0] in ids:
            i,t,y,e,s=fields
            if float(t)<=CUT:
                rows.append(dict(id=i,mjd=t,flux=y,err=e,survey=s))
    rows.sort(key=lambda r:(ids.index(r['id']),float(r['mjd'])))
    assert all(12<=sum(v['id']==r['id'] for v in rows)<=int(r['nopt']) for r in sample)
    save('optical',rows)


def series(i,op,epochs):
    o=[r for r in op if r['id']==i]
    a=sorted((r for r in epochs if r['id']==i),key=lambda r:(float(r['mjd']),r['band']))
    def arr(seq,key):
        return np.array([float(r[key]) for r in seq])
    day=arr(a,'mjd')
    bands=np.array([int(r['band'][-1])-1 for r in a])
    assert len(a)%2==0 and np.all(bands[::2]==0) and np.all(bands[1::2]==1)
    assert np.allclose(day[::2],day[1::2],rtol=0,atol=1e-7)
    assert np.array_equal(day>CUT,arr(a,'late').astype(bool))
    return (arr(o,'mjd'),arr(o,'flux'),arr(o,'err')),(day,bands,arr(a,'flux'),arr(a,'err'))


def kernels(ot,t,b,tau,lag):
    # Rectangle in emission time. F' = phi, F'' = exp(-|t|/tau).
    width=lag*(1+.2*b)
    a=t-1.5*width
    z=t-.5*width
    def F(s):
        return tau*tau*(np.expm1(-np.abs(s)/tau)+np.abs(s)/tau)
    def phi(s):
        return -tau*np.sign(s)*np.expm1(-np.abs(s)/tau)
    X=(phi(z[:,None]-ot)-phi(a[:,None]-ot))/width[:,None]
    K=(F(z[:,None]-a)-F(z[:,None]-z)-F(a[:,None]-a)+F(a[:,None]-z))/np.outer(width,width)
    return X,(K+K.T)/2


def prior(ot,oy,oe,t,b):
    H=helmert(len(oy))
    y=H@oy
    for tau in TAUS:
        Ko=np.exp(-abs(ot[:,None]-ot)/tau)
        kv=[kernels(ot,t,b,tau,lag) for lag in LAGS]
        for s in SIGMAS:
            F=cho_factor(H@(s*s*Ko+np.diag(oe*oe))@H.T)
            P=H.T@cho_solve(F,H)
            ll=-.5*y@cho_solve(F,y)-np.log(np.diag(F[0])).sum()
            for X,K in kv:
                M=s*s*X
                W=M@P
                m=W@oy
                C=W@M.T
                for gain in GAINS:
                    for rho in RHO:
                        yield rho,ll,rho*gain*m,gain**2*(s*s*K-rho*rho*C)


def predict(op,ir):
    """Return late means/covariances and log weights, inspecting early values only."""
    ot,oy,oe=op
    t,b,f,e=ir
    early=t<=CUT
    n=sum(early)
    optical=np.median(oy)
    base=np.array([np.median(f[early&(b==j)]) for j in range(2)])
    assert optical>0 and np.all(base>0) and len(ot)>=12 and max(ot)<=CUT
    noise=(e/base[b])**2+.01**2
    # Eliminate the IR constants before conditioning.
    y=f[early]/base[b[early]]
    H=np.kron(helmert(n//2),np.eye(2))
    R=np.kron(np.ones(((len(b)-n)//2,n//2))/(n//2),np.eye(2))
    Z=np.block([[H,np.zeros((n-2,len(b)-n))],[-R,np.eye(len(b)-n)]])
    offset=R@y
    x=H@y
    D=(Z*noise)@Z.T
    result={r:[] for r in RHO}
    for r,ll,m,K in prior(ot,oy/optical-1,oe/optical,t,b):
        A=Z@K@Z.T+D
        C=np.linalg.cholesky((A+A.T)/2)
        a=Z@m
        w=np.linalg.solve(C[:n-2,:n-2],x-a[:n-2])
        weight=ll-.5*w@w-np.log(C.diagonal()[:n-2]).sum()
        q=C[n-2:,n-2:]
        mu=offset+a[n-2:]+C[n-2:,:n-2]@w
        result[r].append((weight,mu,q@q.T))
    return result,base


def assess(i,op,ir):
    t,b,y,e=ir
    test=t>CUT
    models,base=predict(op,ir)
    flux=y[test]/base[b[test]]
    out=[]
    points=[]
    for r,rows in models.items():
        ll,means,V=[np.array(s) for s in zip(*rows)]
        prob=softmax(ll)
        mu=prob@means
        logpdf=logsumexp(ll+[score(flux-a,C)[1] for a,C in zip(means,V)])-logsumexp(ll)-len(flux)*.5*np.log(2*np.pi)
        bias=means.mean(axis=1)-mu.mean()
        sig=np.sqrt(V.mean(axis=(1,2)))
        g=(flux-mu).mean()
        tail=prob@(ndtr((bias-abs(g))/sig)+ndtr((-bias-abs(g))/sig))
        var=prob@(sig**2+bias**2)
        out.append(dict(id=i,r=r,n=len(flux),nopt=len(op[0]),above=int(np.sum(flux>mu)),
                        excess=g,sd=var**.5,tail=tail,log=logpdf,diff=0.))
        s=np.sqrt(prob@(np.diagonal(V,axis1=1,axis2=2)+(means-mu)**2))
        for j,(mjd,band) in enumerate(zip(t[test],b[test])):
            points.append(dict(id=i,r=r,mjd=mjd,band='W'+str(band+1),
                flux=flux[j]*base[band],mean=mu[j]*base[band],sd=s[j]*base[band]))
    for v in out:
        v['diff']=v['log']-out[0]['log']
    return out,points


def expanded():
    for v in load('echo-peers-visits'):
        if v['cross']=='1' or not v['mjd_abc']:
            continue
        for band in ('1','2'):
            yield dict(id=v['id'],late=v['late'],mjd=v['mjd_abc'],band='W'+band,
                       flux=v['w'+band+'_abc'],err=v['e'+band+'_abc'])


def run(abc=False):
    op=load('peers-optical')
    epochs=list(expanded()) if abc else load('echo-peers-epochs')
    prefix='abc-' if abc else ''
    results=[]
    curves=[]
    for rec in load('echo-peers'):
        i=rec['id']
        u,v=series(i,op,epochs)
        if np.sum(v[0]<=CUT)<16 or np.sum(v[0]>CUT)<10:
            continue
        a,b=assess(i,u,v)
        results+=a
        curves+=b
        print(i,'n=%d delta=%.4g above=%d tail=%.4g'%(a[2]['n'],a[2]['diff'],a[2]['above'],a[2]['tail']),flush=True)
    save(prefix+'predict',results)
    save(prefix+'curves',curves)


if __name__=='__main__':
    if sys.argv[1:]==['--abc']:
        run(True)
    elif len(sys.argv)==2:
        extract(sys.argv[1])
    else:
        run()
