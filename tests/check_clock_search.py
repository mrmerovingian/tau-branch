"""Independent GLS, rank and exposure checks. NumPy, without the analysis code."""
import csv
from math import asin, cos, exp, log, log1p, lgamma, pi, sin, sqrt
from pathlib import Path
import sys

import numpy as np


DATA=Path(__file__).resolve().parents[1]/'data'
GRID=np.arange(20,1201)
CUT=2*log(2362/.05)
NAMES=['J1028+2351','J1053+3024']


def rows(stem,name):
    with (DATA/(stem+'.csv')).open(encoding='ascii') as f:
        return [v for v in csv.DictReader(f) if v['name']==name]


def eq(x,y):
    assert np.allclose(np.asarray(x,float),y,rtol=5e-9,atol=5e-10), (x,y)


def series(name):
    allrows=[(int(x['band']=='r'),float(x['mjd']),float(x['mag']),float(x['raw']),
              float(x['err']),int(x['day'])) for x in rows('epochs-days',name) if x['mag']]
    # Match by time rather than scan ID, with the known variable rejected.
    wise={}
    for x in rows('infrared-observed',name):
        if (x['qual_frame']!='10' or x['moon_masked']!='00' or float(x['qi_fact'])!=1
                or float(x['saa_sep'])<5 or x['cc_flags']!='0000' or x['satnum']!='0000'
                or x['nb']!='1' or set(x['ph_qual'])-set('ABC')
                or any(float(x[b+'sat'])!=0 or not 0<float(x[b+'sigmpro'])<=.3
                       for b in ('w1','w2'))):
            continue
        if name==NAMES[1] and x['idx']=='1':
            continue
        frame=wise.setdefault(float(x['mjd']),{})
        assert x['idx'] not in frame
        frame[x['idx']]=x
    for j,b in enumerate(('w1','w2'),2):
        val,err=b+'mpro',b+'sigmpro'
        ref={idx:np.median([float(f[idx][val]) for f in wise.values() if idx in f])
             for idx in {i for f in wise.values() for i in f if i!='0'}}
        for visit in rows('infrared',name):
            local=[]
            for t,frame in wise.items():
                if abs(t-float(visit['mjd']))>30 or '0' not in frame or len(frame)<4:
                    continue
                correction=np.median([float(x[val])-ref[k] for k,x in frame.items() if k!='0'])
                raw=float(frame['0'][val])
                local.append(raw-correction)
                allrows.append((j,t,raw-correction,raw,float(frame['0'][err]),-int(visit['visit'])))
            assert len(local)==int(visit['n'])
            eq(np.median(local),float(visit[b]))
    return np.asarray(sorted(allrows)).T


def law(name, data, mode):
    b,t,y,raw,err,group=data
    sigma=np.choose(b.astype(int),[.16,.08,.16,.16])
    shift=(180,260) if name==NAMES[0] else (240,340)
    s=t-np.choose(b.astype(int),[0,0,*shift]) if mode=='lagged' else t
    tau={'fast':100,'slow':900}.get(mode,300)
    c=np.diag(err**2)
    for h in np.unique(group):
        w=np.where(group==h)[0]
        c[np.ix_(w,w)]+=((.03 if h>=0 else .04)*(2 if mode=='floor' else 1))**2
    if mode!='white':
        r=np.where(b[:,None]==b,1.,0 if mode=='separate' else .8)
        c+=sigma[:,None]*sigma*r*np.exp(-abs(s[:,None]-s)/tau)
    return (raw if mode=='raw' else y),c


def templates(t, freqs=GRID/12000):
    # Complex exponentials, split into real cosine and sine.
    a=np.exp(2j*pi*np.outer(t-59000,freqs))
    return np.dstack((a.real,a.imag)).reshape(len(t),-1)


def gls(data,y,c):
    b,t=data[:2]
    nuisance=np.array([a for band in np.unique(b) for a in
                       ((b==band),(b==band)*((t-60000)/1000))]).T
    h=np.linalg.inv(c)
    z=h@nuisance
    p=h-z@np.linalg.solve(nuisance.T@z,z.T)
    d=templates(t)
    e=p@d
    q=(y@e).reshape(-1,2)
    g=np.einsum('ikj,ikl->kjl',d.reshape(len(t),-1,2),e.reshape(len(t),-1,2))
    beta=(np.linalg.inv(g)@q[:,:,None])[:,:,0]
    residual=y@p@y
    nu=len(t)-nuisance.shape[1]-2
    scores=-nu*np.log1p(-(q*beta).sum(axis=1)/residual)
    return scores,beta,residual,g,q,p


def spherical(c,d):
    # Exact recurrence for the integral of cos(t)^(d-2), d even.
    def integral(t):
        a=t
        for k in range(2,d,2):
            a=(sin(t)*cos(t)**(k-1)+(k-1)*a)/k
        return a
    return .5-.5*integral(asin(c))/integral(pi/2)


def verify_fit(data,y,c,record):
    n=int((data[0]<2).sum())
    scores,beta,total,g,q,p=gls(data,y,c)
    op,coef,energy,u,r,_=gls(data[:,:n],y[:n],c[:n,:n])
    i,j=scores.argmax(),op.argmax()
    eq(record['score'],scores[i])
    eq(record['period'],12000/GRID[i])
    eq(record['best'],GRID[i])
    eq(record['amplitude'],np.linalg.norm(beta[i]))
    eq(record['scale'],sqrt(total/(len(y)-8)))
    eq(record['phase'],np.arctan2(*beta[i,::-1])%(2*pi))
    eq(record['cut'],CUT)
    eq(record['p_single'],exp(-scores[i]/2))
    eq(record['p_bound'],min(1.,2362*exp(-scores[i]/2)))
    eq(record['opt_period'],12000/GRID[j])
    eq(record['opt_score'],op[j])
    length=sqrt(coef[j]@(g[j]-u[j])@coef[j])
    alignment=coef[j]@(q[j]-r[j])/(length*sqrt(total-energy))
    eq(record['ir_pred'],length)
    eq(record['ir_cos'],alignment)
    eq(record['p_forecast'],spherical(alignment,len(y)-n-4))
    return scores,beta,total,g,p,energy


def beta_test(a,b,x):
    # Here b is integral. Negative-binomial tail by a finite sum.
    term=x**a
    result=term
    for j in range(1,b):
        term*=(a+j-1)*(1-x)/j
        result+=term
    return 2*min(result,1-result)


def noncentral_survival(lam,nu):
    x=1-exp(-CUT/nu)
    # Independent Poisson vs negative binomial count comparison.
    r=np.arange(200)
    b=nu/2
    prob=np.array([exp(-lam/2+j*log(lam/2)-lgamma(j+1)) for j in r])
    nb=np.array([exp(b*log1p(-x)+j*log(x)+lgamma(b+j)-lgamma(b)-lgamma(j+1)) for j in r])
    return prob[::-1].cumsum()[::-1]@nb


def normalized_score(v,g,norm,nu):
    q=v.reshape(len(v),-1,2)
    h=np.linalg.inv(g)
    powers=(q[:,:,0]**2*h[:,0,0]+q[:,:,1]**2*h[:,1,1]
            +2*q[:,:,0]*q[:,:,1]*h[:,0,1])
    best=powers.argmax(axis=1)
    return best,-nu*np.log(1-powers.max(axis=1)/norm)


def draws(k,data,c,p,g,peak,power,extra):
    t,y=data[1:3]
    nu=len(t)-10
    d=templates(t)
    l=np.linalg.cholesky(c)
    b=l.T@p
    v=b@d
    proj=b@l

    rng=np.random.Generator(np.random.PCG64(40000+k))
    z=rng.standard_normal((8191,len(t)))
    norm=np.sum((z@proj)**2,axis=1)
    _,maxima=normalized_score(z@v,g,norm,nu)
    eq(peak['p_mc'],(1+sum(maxima>=float(peak['score'])))/8192)

    rng=np.random.Generator(np.random.PCG64(41000+k))
    u=rng.standard_normal((4096,len(t)))@proj
    phase=rng.uniform(0,2*pi,len(u))
    base=u@v
    for period in (10.,42.5,180.,365.25,600.):
        z0=templates(t,[1/period])
        uv=np.column_stack([np.cos(phase),np.sin(phase)])
        add=uv@(b@z0).T
        delta=uv@((b@z0).T@v)
        for amp in (0.,.02,.04,.08):
            r=power[period,amp]
            total=np.sum((u+amp*add)**2,axis=1)
            j,top=normalized_score(base+amp*delta,g,total,nu)
            eq(r['detect'],(top>=CUT).mean())
            eq(r['recover'],((top>=CUT)&(abs(GRID[j]/12000-1/period)<=1/np.ptp(t))).mean())

    # Reconstruct the ordered innovations for the radial and sign tests.
    h=[]
    for band in range(4):
        ids=np.flatnonzero(data[0]==band)
        block=np.eye(len(t))[ids[1:-1]]
        w=np.interp(t[ids[1:-1]],t[ids[[0,-1]]],[0,1])
        block[:,ids[0]]=w-1
        block[:,ids[-1]]=-w
        h.extend(block)
    h=np.stack(h)
    w=np.linalg.solve(np.linalg.cholesky(h@c@h.T),h)
    e=w@y
    f=w@d
    n=int((data[0]<2).sum()-4)
    def unit(x):
        return np.column_stack([a*np.sqrt(a.shape[1]/(a*a).sum(axis=1))[:,None]
                                for a in (x[:,:n],x[:,n:])])
    row=unit(e[None,:])
    j,s=normalized_score(row@f,g,np.array([nu+2]),nu)
    eq(extra['best'],GRID[j[0]])
    eq(extra['period'],12000/GRID[j[0]])
    eq(extra['score'],s[0])
    rng=np.random.Generator(np.random.PCG64(42000+k))
    count=flip=0
    for nrun in (2048,2048,2048,2047):
        z=unit(rng.standard_normal((nrun,len(e))))
        _,q=normalized_score(z@f,g,np.full(nrun,nu+2),nu)
        count+=np.count_nonzero(q>=s[0])
        y=(rng.integers(2,size=z.shape)*2-1)*e
        _,q=normalized_score(y@f,g,np.full(nrun,e@e),nu)
        flip+=np.count_nonzero(q>=float(peak['score']))
    eq(extra['p_mc'],(1+count)/8192)
    eq(extra['p_flip'],(1+flip)/8192)


def main():
    for i,name in enumerate(NAMES):
        data=series(name)
        n=len(data[0])
        profile=rows('clock-search',name)
        summary,=rows('clock-search-summary',name)
        extra,=rows('clock-search-robust',name)
        assert n==int(summary['n']) and [int(r['k']) for r in profile]==list(GRID)
        eq(summary['days'],np.ptp(data[1]))
        eq(col(profile,'period'),12000/GRID)
        for table in (summary,extra):
            assert int(table['draws'])==8191
            eq(table['p_both'],min(1.,2*float(table['p_mc'])))
        eq(extra['p_flip_both'],min(1.,2*float(extra['p_flip'])))
        power=rows('clock-search-power',name)
        assert len(power)==81
        power={(float(x['period']),float(x['amplitude'])):x for x in power}
        assert set(power)=={(p,k/100) for p in (10,30,42.5,100,180,260,365.25,500,600) for k in range(9)}
        for r in power.values():
            assert 0<=float(r['recover'])<=float(r['detect'])<=1 and int(r['draws'])==4096
            for key in ['recover','detect']:
                eq(float(r[key])*4096,round(float(r[key])*4096))
        records=rows('clock-search-checks',name)
        assert len(records)==8 and {r['model'] for r in records}=={
            'base','raw','fast','slow','separate','lagged','floor','white'}
        for r in records:
            y,c=law(name,data,r['model'])
            s,beta,energy,g,p,oenergy=verify_fit(data,y,c,r)
            if r['model']!='base':
                continue
            assert all(r[key]==summary[key] for key in r if key!='model')
            eq(col(profile,'score'),s)
            eq(col(profile,'amplitude'),np.linalg.norm(beta,axis=1))
            lam=np.linalg.eigvalsh(g)[:,0]*col(profile,'a90')**2
            eq(lam,lam[0])
            eq(noncentral_survival(lam[0],n-10),.9)
            m=int((data[0]<2).sum()-4)
            h=n-8-m
            eq(extra['opt_scale'],sqrt(oenergy/m))
            eq(extra['ir_scale'],sqrt((energy-oenergy)/h))
            target=beta_test(m/2,h//2,oenergy/energy)
            eq(float(extra['p_scale'])/target,1)
            if '--draws' in sys.argv:
                draws(i,data,c,p,g,summary,power,extra)
    print('GLS profiles, 16 sensitivity cases, optical predictions, variance tests and 90% curves passed.')
    if '--draws' in sys.argv:
        print('All three null calibrations and 40 injection settings independently reproduced.')


def col(rows,key):
    return np.array([float(r[key]) for r in rows])


if __name__=='__main__':
    main()
