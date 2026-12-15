"""Predictive distribution for the unchanged 0.42 late-data statistic.

Only the fixed early optical and IR contrasts determine the grid weights.
The query uses the late dates and quoted errors, not their fluxes.
NumPy and SciPy. See notes/echo-mixture.md.
"""
import numpy as np
from scipy.linalg import block_diag, helmert
from scipy.special import logsumexp, ndtr, softmax
from scipy.stats import chi2
from dust_radii import save
from echo_predict import (inputs, TAUS, SIGMAS, patches, transfer, autocov,
                          crosscov, score)
from echo_forecast import epochs, CUTOFF, PRIMARY, disk_amplitude


def setup(opt,ir):
    u,o,err,_=opt
    t,b,y,e=ir
    past=t<=CUTOFF
    assert np.any(past) and not past.all() and not np.any(np.diff(past.astype(int))>0)
    base=np.array([np.median(y[past&(b==j)]) for j in (0,1)])
    a=np.eye(2)[b[past]]
    n=len(u)+len(a)
    h=helmert(len(u))
    # H projects onto 78 optical and 24 infrared contrasts. T gives
    # later fluxes relative to the early means in their own bands.
    order=np.argsort(b[past],kind='stable')
    g=block_diag(*[helmert(int(sum(v))) for v in a.T])[:,np.argsort(order)]
    H=block_diag(h,g)
    T=np.zeros((sum(~past),n+sum(~past)))
    T[:,n:]=np.eye(sum(~past))
    T[:,len(u):n]=-np.eye(2)[b[~past]]@(a.T/a.sum(axis=0)[:,None])
    v=np.r_[o,y[past]]
    Z=np.vstack((np.pad(H,((0,0),(0,len(T)))),T))
    return H@v, -T[:,:n]@v, Z, base, np.r_[err,e]**2, np.r_[np.zeros(len(u)),base[b]**2]


def kernel(opt,ir,W,tau):
    t,b=ir[:2]
    u=opt[0]
    disc=disk_amplitude()[b]
    C=crosscov(*W,tau,t)*disc[None,:]
    I=autocov(*W,tau)+C+C.T+np.outer(disc,disc)*np.exp(-abs(t[:,None]-t)/tau)
    X=crosscov(*W,tau,u)+disc[:,None]*np.exp(-abs(t[:,None]-u)/tau)
    O=np.exp(-abs(u[:,None]-u)/tau)
    return np.block([[O,X.T],[X,I]])


def predict(y,level,cov):
    # A single joint Cholesky yields the early density and the conditional
    # predictive Cholesky. The independent law has no optical/IR cross-block.
    j=len(y)
    L=np.linalg.cholesky(cov)
    z=np.linalg.solve(L[:j,:j],y)
    early=-.5*z@z-np.log(L.diagonal()[:j]).sum()
    return early,level+L[j:,:j]@z,L[j:,j:]@L[j:,j:].T


def grid(opt,ir,taus,sigmas,floors):
    y,level,Z,base,D,E=setup(opt,ir)
    W=transfer(ir,patches(*PRIMARY))[0]
    noise={f:(Z*(D+f*f*E))@Z.T for f in floors}
    grids={f:[] for f in floors}
    for tau in taus:
        k=kernel(opt,ir,W,tau)
        projected=Z@k@Z.T
        for sigma in sigmas:
            S=sigma*sigma*projected
            for floor in floors:
                full=S+noise[floor]
                echo=predict(y,level,full)
                j=len(opt[0])-1
                full[:j,j:]=0.
                full[j:,:j]=0.
                independent=predict(y,level,full)
                grids[floor].append((tau,sigma,echo,independent))
    return grids,base


def imhof(q,lam,delta2,sub=4,order=14,eps=1.e-10):
    """P(sum(lam*(normal+delta)^2) >= q) by Fourier inversion.
    The omitted tail is bounded by eps in exact arithmetic. The finite
    integral is numerical and should be checked at a finer resolution.
    """
    p=len(lam)/2
    T=.5*np.exp(-np.mean(np.log(lam)))*(eps*p*np.pi)**(-1/p)
    # Refine close to zero when a large eigenvalue makes the initial
    # characteristic function oscillate or decay much faster than q.
    start=min(T,1/sub)
    n=max(0,int(np.ceil(np.log2(start*np.sum(lam*(1+delta2))))))
    edges=np.r_[0.,start*2.**(-np.arange(n,0,-1)),np.arange(1/sub,T,1/sub),T]
    x,w=np.polynomial.legendre.leggauss(order) if (sub,order)!=(4,14) else GAUSS
    t=(edges[:-1,None]+np.diff(edges)[:,None]*(x+1)/2).ravel()
    weights=(np.diff(edges)[:,None]*w/2).ravel()
    a=2*t[:,None]*lam
    phase=.5*np.sum(np.arctan(a)+a/(1+a*a)*delta2,axis=1)-q*t
    mag=np.exp(-np.sum(.25*np.log1p(a*a)+.5*a*a/(1+a*a)*delta2,axis=1))
    return .5+float(weights@(mag*np.sin(phase)/t))/np.pi


GAUSS=np.polynomial.legendre.leggauss(14)


def project(m,V,m0,R):
    L=np.linalg.inv(np.linalg.cholesky(R))
    lam,U=np.linalg.eigh(L@V@L.T)
    delta2=(U.T@L@(m-m0))**2/lam
    return lam,delta2


def refine(values,k):
    return np.exp(np.interp(np.arange(k*(len(values)-1)+1)/k,
                            np.arange(len(values)),np.log(values))) if k>1 else np.array(values)


def trapezoid(x):
    x=np.log(x)
    return np.diff(np.r_[x[0],(x[1:]+x[:-1])/2,x[-1]])


def evaluate(ir,base,grid,ref,floor,k,taus,sigmas):
    t,b,y,_=ir
    late=t>CUTOFF
    bt=b[late]
    flux=y[late]
    a=1/(len(bt)*base[bt])
    _,m0,R=ref
    Q=score(flux-m0,R)[0]
    rows=[]
    for tau,sigma,(early,m,V),(ind,u,B) in grid:
        lam,delta2=project(m,V,m0,R)
        # This is the SAME test ellipse for every component.
        tail=imhof(Q,lam,delta2)
        rows.append(dict(floor=floor,tau=tau,sigma=sigma,early=early,ind=ind,
                         tail=tail,later=score(flux-m,V)[1],other=score(flux-u,B)[1],
                         shift=a@(flux-m),spread=np.sqrt(a@V@a)))
    tables=[]
    area=np.outer(trapezoid(taus),trapezoid(sigmas)).ravel()
    priors={'log':area}
    if k==1:
        priors.update(nodes=np.ones(len(grid)),fixed=np.array([
            float(t==240 and s==.07) for t,s,*_ in grid]))
    if k>=4:
        priors.update(linear=area*np.array([t*s for t,s,*_ in grid]))
    def col(name):
        return np.array([z[name] for z in rows])
    for name,prior in priors.items():
        ll=np.full(len(prior),-np.inf)
        ll[prior>0]=np.log(prior[prior>0])
        we=softmax(ll+col('early'))
        wi=softmax(ll+col('ind'))
        delta=(logsumexp(ll+col('early')+col('later'))-logsumexp(ll+col('early'))
               -logsumexp(ll+col('ind')+col('other'))+logsumexp(ll+col('ind')))
        err=we@col('shift')
        z=col('spread')
        spread=np.sqrt(we@(z*z+(col('shift')-err)**2))
        # A second, exploratory statistic. Fold around the mixture mean.
        tails=ndtr((col('shift')-err-abs(err))/z)+ndtr((err-col('shift')-abs(err))/z)
        tables.append(dict(floor=floor,k=k,prior=name,n=len(grid),q=Q,
            plug=chi2.sf(Q,18),tail=we@col('tail'),diff=delta,
            excess=err,sd=spread,level=we@tails,weight=we.max(),
            tremote=we@(col('tau')>=960-1.e-5),indweight=wi.max()))
        if name=='nodes':
            for r,x,y in zip(rows,we,wi):
                r.update(weight=x,indweight=y)
    return tables,rows


def run():
    opt=inputs()[0]
    ir=epochs()
    tables,details,ref=[],[],{}
    for k in (1,2,4,8):
        taus=refine(TAUS,k)
        sigmas=refine(SIGMAS,k)
        floors=(0.,.01,.02) if k in (1,4) else (.01,)
        grids,base=grid(opt,ir,taus,sigmas,floors)
        for f,g in grids.items():
            if k==1:
                ref[f]=next(r[2] for r in g if r[:2]==(240,.07))
            table,rows=evaluate(ir,base,g,ref[f],f,k,taus,sigmas)
            for r in table:
                print(f,k,r['prior'],'Q-tail %.7g, avg-tail %.6g, log difference %.5g'%(
                    r['tail'],r['level'],r['diff']),flush=True)
            tables+=table
            if k==1:
                details+=rows
    save('-mixture',tables)
    save('-mixture-grid',details)


if __name__=='__main__':
    run()
