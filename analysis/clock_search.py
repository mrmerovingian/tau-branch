"""Coherent sinusoid across ZTF and NEOWISE with correlated red noise.

NumPy. Input files and assumptions are documented in notes/clock-search.md.
"""
import csv
from math import atan2, exp, expm1, lgamma, log, log1p, pi
from pathlib import Path
from statistics import median

import numpy as np

if __package__:
    from .infrared import good, groups, key, read, select
else:
    from infrared import good, groups, key, read, select


DATA = Path(__file__).resolve().parents[1] / 'data'
NAMES = ('J1028+2351', 'J1053+3024')
GRID = np.arange(20, 1201)
BASE = 12000.
CUT = 2*log(len(NAMES)*len(GRID)/.05)
PERIODS = [10.,30.,42.5,100.,180.,260.,365.25,500.,600.]
NULL_DRAWS = 8191
INJECTIONS = 4096


def save(label, rows):
    with (DATA/('clock-search'+label+'.csv')).open('w', encoding='ascii', newline='') as f:
        writer = csv.DictWriter(f, rows[0].keys(), lineterminator='\n')
        writer.writeheader()
        for r in rows:
            writer.writerow({k: format(v,'.12g') if isinstance(v,(float,np.floating)) else v
                             for k,v in r.items()})


def data(name):
    rows=[]
    for r in read('epochs-days'):
        if r['name']==name and r['mag']:
            rows.append((float(r['mjd']), 'gr'.index(r['band']), float(r['mag']),
                         float(r['raw']), float(r['err']), int(r['day'])))
    chosen=select(read('infrared-field'),name)
    active=[j for j,c in enumerate(chosen) if j and all(v in '0123' for v in c['var_flg'][:2])]
    raw=[r for r in read('infrared-observed') if r['name']==name]
    src=[{key(r):r for r in raw if int(r['idx'])==j and good(r)} for j in range(6)]
    ref={(b,j):median(float(r[b+'mpro']) for r in src[j].values())
         for b in ('w1','w2') for j in active}
    for visit,group in enumerate(groups(raw),1):
        for frame in sorted({key(r) for r in group}):
            stars=[j for j in active if frame in src[j]]
            if frame not in src[0] or len(stars)<3:
                continue
            r=src[0][frame]
            for i,b in enumerate(['w1','w2'],2):
                drift=median(float(src[j][frame][b+'mpro'])-ref[b,j] for j in stars)
                value=float(r[b+'mpro'])
                rows.append((float(r['mjd']),i,value-drift,value,float(r[b+'sigmpro']),-visit))
    t,b,y,raw,err,group=np.asarray(sorted(rows,key=lambda r:(r[1],r[0]))).T
    return t,b.astype(int),y,raw,err,group


def covariance(obs, tau=300., rho=.8, delay=(0.,0.), white=False, floor=1.):
    t,b,_,_,err,group=obs
    noise=np.where(b<2,.03,.04)*floor
    c=np.diag(err**2)+np.outer(noise,noise)*(group[:,None]==group)
    if not white:
        sigma=np.array([.16,.08,.16,.16])[b]
        u=t-np.array([0.,0.,*delay])[b]
        c+=np.outer(sigma,sigma)*np.exp(-np.abs(np.subtract.outer(u,u))/tau)*(
            rho+(1-rho)*(b[:,None]==b))
    return c


def design(t,frequency):
    a=2*pi*(t[:,None]-59000.)*np.asarray(frequency)
    return np.stack([np.cos(a),np.sin(a)],axis=2).reshape(len(t),-1)


def statistic(power, total, nu):
    return -nu*np.log1p(-power/total)


class Scan:
    def __init__(self, obs, c):
        t,b,y,raw,_,_=obs
        self.t=t
        self.L=np.linalg.cholesky(c)
        flags=np.eye(int(b.max())+1)[b]
        base=np.column_stack([flags, flags*(t[:,None]-59000)/1000])
        self.Q=np.linalg.qr(np.linalg.solve(self.L,base))[0]
        self.nu=len(t)-base.shape[1]-2
        self.y,self.raw=self.project(np.column_stack([y,raw])).T
        self.d=self.project(design(t,GRID/BASE))
        self.blocks=self.d.T.reshape(-1,2,len(t)).transpose(0,2,1)
        q,self.r=np.linalg.qr(self.blocks)
        self.basis=q.transpose(0,2,1).reshape(-1,len(t))

    def project(self, values):
        z=np.linalg.solve(self.L,values)
        return z-self.Q@(self.Q.T@z)

    def evaluate(self, raw=False):
        y=self.raw if raw else self.y
        uv=(self.basis@y).reshape(-1,2)
        coef=np.linalg.solve(self.r,uv[:,:,None])[:,:,0]
        score=statistic((uv**2).sum(axis=1),y@y,self.nu)
        j=int(score.argmax())
        a,b=coef[j]
        return (dict(best=GRID[j],period=BASE/GRID[j],score=score[j],amplitude=np.hypot(a,b),
                     phase=atan2(b,a)%(2*pi),scale=np.sqrt((y@y)/(self.nu+2)),
                     cut=CUT,p_single=exp(-score[j]/2),
                     p_bound=min(1.,2*len(GRID)*exp(-score[j]/2))),
                score,coef)


def unit90(nu):
    # Noncentral Beta survivor function by conditioning on the Poisson count.
    x=-expm1(-CUT/nu)
    term=exp(-CUT/2)
    cdf=term
    surv=[cdf]
    for j in range(1,180):
        term*=x*(nu/2+j-1)/j
        cdf+=term
        surv.append(cdf)
    lo,hi=0.,80.
    for _ in range(60):
        lam=(lo+hi)/2
        mass=exp(-lam/2)
        p=mass*surv[0]
        for j in range(1,len(surv)):
            mass*=lam/(2*j)
            p+=mass*surv[j]
        if p>=.9:
            hi=lam
        else:
            lo=lam
    assert hi<80.
    return hi


def confirm(scan, optical, raw=False):
    # In the joint whitened coordinates, the residual subspace of optical
    # data alone is nested inside the joint residual subspace.
    peak,_,coef=optical.evaluate(raw)
    j=int(peak['best']-GRID[0])
    n=len(optical.t)
    def complement(full,part):
        z=full.copy()
        z[:n]-=part
        return z
    y=complement(scan.raw,optical.raw) if raw else complement(scan.y,optical.y)
    f=complement(scan.blocks[j],optical.blocks[j])@coef[j]
    length=np.linalg.norm(f)
    alignment=(f@y)/(length*np.linalg.norm(y))
    dim=scan.nu-optical.nu
    # A direction chosen using only optical measurements is independent of
    # the remaining standardized residual direction in the Gaussian null.
    x,w=np.polynomial.legendre.leggauss(96)
    def integral(a):
        v=(1+a)/2 + x*(1-a)/2
        return (1-a)/2*(w@((1-v*v)**((dim-3)/2)))
    return dict(opt_period=peak['period'],opt_score=peak['score'],ir_pred=length,
                ir_cos=alignment,p_forecast=integral(alignment)/(2*integral(0.)))


def scale_probability(x, m, n):
    """Two-sided Beta(m/2,n/2) probability by quadrature about the mode."""
    a,b=m/2,n/2
    g,w=np.polynomial.legendre.leggauss(192)
    mode=(a-1)/(a+b-2)
    c=lgamma(a+b)-lgamma(a)-lgamma(b)
    def cdf(t):
        y=t*(1+g)/2
        return t/2*(w@np.exp(c+(a-1)*np.log(y)+(b-1)*np.log1p(-y)))
    if x>mode:
        a,b=b,a
        p=cdf(1-x)
    else:
        p=cdf(x)
    return 2*min(p,1-p)


def robust(name,obs,c,peak,seed):
    # Remove trends by fixed contrasts against the two endpoints of each
    # band. Cholesky order g,r,W1,W2 makes the first block optical only.
    t,b,y=obs[:3]
    h=[]
    for j in range(4):
        ids=np.where(b==j)[0]
        first,last=ids[0],ids[-1]
        for u in ids[1:-1]:
            f=(t[u]-t[first])/(t[last]-t[first])
            row=np.zeros(len(t))
            row[u],row[first],row[last]=1.,f-1.,-f
            h.append(row)
    h=np.array(h)
    l=np.linalg.cholesky(h@c@h.T)
    z=np.linalg.solve(l,h@y)
    d=np.linalg.solve(l,h@design(t,GRID/BASE))
    q=np.linalg.qr(d.T.reshape(-1,2,len(z)).transpose(0,2,1))[0]
    basis=q.transpose(0,2,1).reshape(-1,len(z))
    m=int(np.sum(b<2)-4)
    n=len(z)-m
    a,b=z[:m]@z[:m],z[m:]@z[m:]
    def scores(x):
        energy=np.sum(x*x,axis=1)
        signal=x@basis.T
        return statistic(signal[:,::2]**2+signal[:,1::2]**2,energy[:,None],len(z)-2)
    def rescale(x):
        for group in (x[:,:m],x[:,m:]):
            group *= np.sqrt(group.shape[1])/np.linalg.norm(group,axis=1,keepdims=True)
        return x
    base=scores(z[None])[0]
    assert abs(base.max()-peak['score'])<1e-7
    observed=scores(rescale(z[None].copy()))[0]
    j=observed.argmax()
    rng=np.random.Generator(np.random.PCG64(seed))
    hit=flip=0
    for count in (2048,2048,2048,NULL_DRAWS-6144):
        u=rng.standard_normal((count,len(z)))
        hit+=np.count_nonzero(scores(rescale(u)).max(axis=1)>=observed[j])
        signs=2*rng.integers(2,size=u.shape)-1
        flip+=np.count_nonzero(scores(z*signs).max(axis=1)>=base.max())
    p=(1+hit)/(NULL_DRAWS+1)
    f=(1+flip)/(NULL_DRAWS+1)
    return dict(name=name,opt_scale=np.sqrt(a/m),ir_scale=np.sqrt(b/n),
                p_scale=scale_probability(a/(a+b),m,n),best=GRID[j],
                period=BASE/GRID[j],score=observed[j],p_mc=p,p_both=min(1.,2*p),
                p_flip=f,p_flip_both=min(1.,2*f),draws=NULL_DRAWS)


def draw(scan, rng, n):
    z=rng.standard_normal((n,len(scan.t)))
    z-=z@scan.Q@scan.Q.T
    r=(z@scan.basis.T).reshape(n,-1,2)
    return z,np.sum(z*z,axis=1),r[:,:,0].copy(),r[:,:,1].copy()


def null_test(scan, seed, observed):
    rng=np.random.Generator(np.random.PCG64(seed))
    maxima=[]
    for count in (2048,2048,2048,NULL_DRAWS-6144):
        _,norm,u,v=draw(scan,rng,count)
        maxima.extend(statistic((u*u+v*v).max(axis=1),norm,scan.nu))
    return (1+int(np.count_nonzero(np.asarray(maxima)>=observed)))/(NULL_DRAWS+1)


def power(name, scan, seed):
    rng=np.random.Generator(np.random.PCG64(seed))
    z,energy,u,v=draw(scan,rng,INJECTIONS)
    phase=rng.uniform(0,2*pi,INJECTIONS)
    angle=np.column_stack([np.cos(phase),np.sin(phase)])
    span=np.ptp(scan.t)
    templates=scan.project(design(scan.t,1/np.array(PERIODS)))
    for j,period in enumerate(PERIODS):
        d=templates[:,2*j:2*j+2]
        dot=2*np.sum((z@d)*angle,axis=1)
        size=np.sum((angle@(d.T@d))*angle,axis=1)
        h=scan.basis@d
        a=angle@h[::2].T
        b=angle@h[1::2].T
        for step in range(9):
            amp=step/100
            total=energy+amp*dot+amp**2*size
            proj=(u+amp*a)**2+(v+amp*b)**2
            best=proj.argmax(axis=1)
            detects=statistic(proj[np.arange(len(proj)),best],total,scan.nu)>=CUT
            correct=np.abs(GRID[best]/BASE-1/period)<=1/span
            yield dict(name=name,period=period,amplitude=amp,detect=detects.mean(),
                       recover=(correct&detects).mean(),draws=INJECTIONS)


def main():
    profiles,summaries,powers,checks,stress=[],[],[],[],[]
    for i,name in enumerate(NAMES):
        obs=data(name)
        t,b=obs[:2]
        n=int(np.sum(b<2))
        o=tuple(x[:n] for x in obs)
        delays=[(180,260),(240,340)][i]
        cases={'base':{},'fast':dict(tau=100.),'slow':dict(tau=900.),'separate':dict(rho=0.),
               'lagged':dict(delay=delays),'floor':dict(floor=2.),'white':dict(white=True)}
        for label,settings in cases.items():
            c=covariance(obs,**settings)
            scan=Scan(obs,c)
            opt=Scan(o,c[:n,:n])
            peak,s,coef=scan.evaluate()
            check=confirm(scan,opt)
            checks.append(dict(name=name,model=label,**peak,**check))
            if label!='base':
                continue
            raw,_,_=scan.evaluate(raw=True)
            checks.append(dict(name=name,model='raw',**raw,**confirm(scan,opt,True)))
            stress.append(robust(name,obs,c,peak,42000+i))
            prob=null_test(scan,40000+i,peak['score'])
            summary=dict(name=name,n=len(t),days=np.ptp(t),**peak,p_mc=prob,
                         p_both=min(1.,2*prob),draws=NULL_DRAWS,**check)
            print(summary,flush=True)
            summaries.append(summary)
            a90=np.sqrt(unit90(scan.nu))/np.linalg.svd(scan.r,compute_uv=False)[:,1]
            for k,score,(a,d),amp in zip(GRID,s,coef,a90):
                profiles.append(dict(name=name,k=k,period=BASE/k,score=score,
                                     amplitude=np.hypot(a,d),a90=amp))
            powers.extend(power(name,scan,41000+i))
    for suffix,rows in [('',profiles),('-summary',summaries),('-power',powers),('-checks',checks),
                        ('-robust',stress)]:
        save(suffix,rows)


if __name__=='__main__':
    main()
