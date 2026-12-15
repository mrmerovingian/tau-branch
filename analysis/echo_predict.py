"""Conditional light curves for J0209 with exact OU / finite patch covariance.
Requires NumPy and SciPy. Observer days, mJy. See notes/echo-predict.md.
"""
from functools import lru_cache
from math import cos, radians
import numpy as np
from scipy.linalg import cho_factor, cho_solve, helmert
from scipy.stats import chi2
from dust_radii import heat, radius, records, save

ID='1716222'
TAUS=(30,60,120,240,480,960,1920,3840)
SIGMAS=(.01,.02,.035,.05,.07,.10,.15,.20,.30)
CAL=(0.,.03)


def values(rows,key):
    return np.array([float(r[key]) for r in rows])


def inputs():
    op=[r for r in records('echo-optical') if r['id']==ID]
    ir=sorted((r for r in records('echo-six-flux') if r['id']==ID),
              key=lambda x:(x['band'],float(x['mjd'])))
    t=values(op,'mjd')
    o=values(op,'flux')
    s=np.median(o)
    g=np.array([r['survey'] for r in op])
    d=values(ir,'mjd')
    b=np.array([int(r['band'][1])-1 for r in ir])
    assert len(t)==79 and np.bincount(b).tolist()==[15,16]
    return (t,o/s-1,values(op,'err')/s,g), (d,b,values(ir,'adc'),values(ir,'adc_err'))


def score(y,K):
    L=cho_factor(K)
    q=float(y@cho_solve(L,y))
    return q, -.5*q-np.log(np.diag(L[0])).sum()


def train(opt,cal):
    t,y,e,g=opt
    noise=np.diag(e**2)+cal**2*(g[:,None]==g)
    P=helmert(len(t))
    rows=[]
    for tau in TAUS:
        k=np.exp(-abs(t[:,None]-t)/tau)
        for sigma in SIGMAS:
            q,ll=score(P@y,P@(sigma**2*k+noise)@P.T)
            rows.append(dict(cal=cal,tau=tau,sigma=sigma,q=q,log=ll))
    best=max(rows,key=lambda x:x['log'])
    return best,rows


def conditioning(opt,cal,tau,sigma):
    t,y,e,g=opt
    K=np.exp(-abs(t[:,None]-t)/tau)
    K+=(np.diag(e**2)+cal**2*(g[:,None]==g))/sigma**2
    inv=cho_solve(cho_factor(K),np.eye(len(y)))
    w=inv.sum(axis=0)
    # Precision on contrasts, integrating one unknown optical level.
    P=inv-np.outer(w,w)/w.sum()
    return P,P@y


@lru_cache(None)
def data(key):
    return records(key)


def patches(origin,mode,mix,angle):
    key='dust-radii-sectors' if angle else 'dust-radii-patches'
    p=[r for r in data(key) if r['origin']==origin and r['mode']==mode and
       int(r['mix'])==mix and int(r['step'])==10 and float(r.get('angle',0))==angle]
    if not p:
        return None
    obj=next(r for r in data('dust-radii') if r['id']==ID and r['mode']==mode)
    src=next(r for r in data('dust-radii-source') if r['origin']==origin)
    L=10**float(src['logL'])
    z=float(obj['z'])
    scales=[float(obj['m'+j])*float(src['relative'])/float(obj['x'+j]) for j in ('1','2')]
    width=cos(radians(angle))
    items=[]
    for v in p:
        b,T,i,n=(int(v[k]) for k in ('beta','T','i','n'))
        lo=(1-width)/2+width*i/n
        dist=2*(1+z)*radius(L,T,b)
        _,g1,_,g2=heat(z,T,b)
        area=width*float(v['share'])/n
        items.append((lo*dist,(lo+width/n)*dist,area*scales[0]*g1,area*scales[1]*g2))
    return np.array(items)


def transfer(ir,p):
    """Kernel integrals in mJy. Each row of W contains heights over [x_i,x_{i+1}]."""
    t,b=ir[:2]
    left=t[:,None]-p[:,1]
    right=t[:,None]-p[:,0]
    heights=p[:,2:].T[b]/(p[:,1]-p[:,0])
    def weights(a,z):
        x=np.unique(np.r_[a.ravel(),z.ravel()])
        w=np.zeros((len(x),len(t)))
        idx=np.arange(len(t))[:,None]
        np.add.at(w,(np.searchsorted(x,a),idx),heights)
        np.add.at(w,(np.searchsorted(x,z),idx),-heights)
        return x,np.cumsum(w,axis=0)[:-1]
    return weights(left,right),weights(2*t[:,None]-right,2*t[:,None]-left)


def autocov(x,w,tau):
    # Running OU state: L_i,j = cov(f(x_i), accumulated j up to x_i).
    d=np.diff(x)/tau
    a=np.exp(-d)
    u=-np.expm1(-d)
    area=2*tau*tau*(d-u)
    q=tau*u[:,None]*w
    L=np.zeros_like(w)
    for i in range(1,len(L)):
        L[i]=a[i-1]*L[i-1]+q[i-1]
    half=q.T@L
    return (area[:,None]*w).T@w+half+half.T


def crosscov(x,w,tau,t):
    def primitive(r):
        return -np.sign(r)*tau*np.expm1(-abs(r)/tau)
    return (np.diff(primitive(x[None,:]-t[:,None]),axis=1)@w).T


def model(ir,P,Py,sigma,cross,cov,noise_factor=1):
    t,b,y,e=ir
    # Orthonormal contrasts within each band remove both unknown IR constants.
    H=np.zeros((len(y)-2,len(y)))
    cut=int((b==0).sum())
    H[:cut-1,:cut]=helmert(cut)
    H[cut-1:,cut:]=helmert(len(b)-cut)
    prior=cov*sigma**2
    pred=cross@Py
    K=prior-sigma**2*cross@P@cross.T
    K=(K+K.T)/2
    no=np.diag((e*noise_factor)**2)
    Q,ll=score(H@(y-pred),H@(K+no)@H.T)
    _,unc=score(H@y,H@(prior+no)@H.T)
    Q0,ll0=score(H@y,H@no@H.T)
    fraction=1-np.trace(H@K@H.T)/np.trace(H@prior@H.T)
    S=H.T@H
    curve=S@pred
    error=np.sqrt(np.maximum(0,np.diag(S@K@S)))
    return (dict(q=Q,tail=chi2.sf(Q,len(H)),constant=Q0,vsflat=ll-ll0,
                 vsind=ll-unc,known=fraction),curve,error,S@y,np.sqrt(np.diag(S@no@S)))


def run():
    opt,ir=inputs()
    grid=[]
    drivers={}
    for cal in CAL:
        best,rows=train(opt,cal)
        grid+=rows
        print('optical',best)
        drivers['fit' if not cal else 'survey']=(cal,best['tau'],best['sigma'])
    drivers.update(short=(0.,60,.07),long=(0.,960,.07))
    cond={k:conditioning(opt,*v) for k,v in drivers.items()}
    out,curves=[],[]
    maps=[(o,m,b,0) for o in ('Mandal','Rakshit') for m in ('adc','jav','gap') for b in (0,1)]
    maps.extend(('Rakshit',m,1,a) for m in ('adc','jav','gap') for a in (5,10,20,30,45,60))
    for origin,mode,mix,angle in maps:
        p=patches(origin,mode,mix,angle)
        if p is None:
            continue
        key=dict(origin=origin,mode=mode,mix=mix,angle=angle)
        forward,reverse=transfer(ir,p)
        gain=p[:,2:].sum(axis=0)
        pre={}
        for law,(cal,tau,sigma) in drivers.items():
            if tau not in pre:
                K=autocov(*forward,tau)
                X=crosscov(*forward,tau,opt[0])
                R=crosscov(*reverse,tau,opt[0])
                pre[tau]=(K,X,R)
            K,X,R=pre[tau]
            P,Py=cond[law]
            meta=dict(**key,law=law,tau=tau,sigma=sigma)
            row,mean,sd,obs,err=model(ir,P,Py,sigma,X,K)
            # Within-band time shift changes sign. The two-band covariance
            # can change, since the W1 and W2 responses differ.
            if 'reverse' not in pre:
                pre['reverse']={}
            if tau not in pre['reverse']:
                pre['reverse'][tau]=autocov(*reverse,tau)
            reverse_row=model(ir,P,Py,sigma,R,pre['reverse'][tau])[0]
            a=ir[0]
            g=gain[ir[1]]
            instant=model(ir,P,Py,sigma,g[:,None]*np.exp(-abs(a[:,None]-opt[0])/tau),
                          np.outer(g,g)*np.exp(-abs(a[:,None]-a)/tau))[0]
            out.append(dict(**meta,**row,versus_reverse=row['vsflat']-reverse_row['vsflat'],
                            versus_instant=row['vsflat']-instant['vsflat'],gain1=gain[0],gain2=gain[1]))
            for i,day in enumerate(a):
                curves.append(dict(**key,law=law,band=int(ir[1][i]+1),day=day,
                                  observed=obs[i],error=err[i],pred=mean[i],sigma=sd[i]))
    for suffix,items in (('-driver',grid),('-predict',out),('-curves',curves)):
        save(suffix,items)
    return out


if __name__=='__main__':
    run()
