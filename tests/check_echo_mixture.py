"""Independent joint-system, fixed-test and Monte Carlo checks on J0209."""
import numpy as np
from scipy.special import softmax
from scipy.stats import ncx2
from check_echo_forecast import panel, ep, fc
import echo_mixture as em


def test():
    opt,ir=ep.inputs()[0],fc.epochs()
    t,b,flux,e=ir
    unseen=t>fc.CUTOFF
    hidden=(t,b,np.where(unseen,np.nan,flux),e)
    taus=np.array(ep.TAUS)
    sig=np.array(ep.SIGMAS)
    grids,base=em.grid(opt,hidden,taus,sig,[.01])
    rows=grids[.01]
    _,m0,R=next(a for t,s,a,_ in rows if (t,s)==(240,.07))
    ref=ep.records('dust-radii-shift')
    det=[r for r in ep.records('dust-radii-mixture-grid') if float(r['floor'])==.01]
    tbl=ep.records('dust-radii-mixture')
    assert len(rows)==len(det)==len(ref)==72 and len(tbl)==18
    fixed=ep.records('dust-radii-future')
    for r in tbl:
        if r['prior']=='fixed':
            old=next(x for x in fixed if x['origin']=='Rakshit' and x['mode']=='jav'
                and x['mix']=='1' and x['angle']=='10' and float(x['floor'])==float(r['floor']))
            assert abs(float(r['tail'])-float(old['p']))<1.e-9
            assert abs(float(r['diff'])-float(old['independent']))<1.e-8
    for lam in (.15,.7,1,2.9,7.):
        for delta in (0.,1.,4.):
            q=29.88
            assert abs(em.imhof(q,np.full(18,lam),np.full(18,delta))-ncx2.sf(q/lam,18,18*delta))<2e-8
    p=ep.patches(*fc.PRIMARY)
    weights=softmax([a[0] for _,_,a,_ in rows])
    np.testing.assert_allclose(weights,ep.values(ref,'wfull'),atol=1.e-10)
    np.testing.assert_allclose(ep.values(det,'weight'),weights,atol=1.e-10)
    q0=ep.score(flux[unseen]-m0,R)[0]
    for (tau,sigma,(_,m,V),_),r in zip(rows,det):
        if tau in (60,240,3840) and sigma in (.035,.07,.3):
            pred,S=panel(opt,ir,p,tau,sigma,.01)
            np.testing.assert_allclose(m,pred,atol=1e-8)
            np.testing.assert_allclose(V,S,atol=1e-8)
        # Same test ellipse, finer quadrature.
        value=em.imhof(q0,*em.project(m,V,m0,R),sub=12,order=18,eps=1.e-12)
        assert abs(value-float(r['tail']))<2.e-8
    rng=np.random.default_rng(4301)
    n=400000
    L=np.linalg.inv(np.linalg.cholesky(R))
    mass=0
    rise=0
    ht=1/(18*base[b[unseen]])
    ref_mean=np.average([ht@a[1] for _,_,a,_ in rows],weights=weights)
    for count,(_,_,(_,m,V),_) in zip(rng.multinomial(n,weights),rows):
        sample=m+rng.standard_normal((count,len(m)))@np.linalg.cholesky(V).T
        mass+=sum(np.sum(((sample-m0)@L.T)**2,axis=1)>=q0)
        rise+=sum(abs(sample@ht-ref_mean)>=abs(ht@flux[unseen]-ref_mean))
    exact=next(r for r in tbl if r['prior']=='nodes' and float(r['floor'])==.01)
    for field,num in [('tail',mass),('level',rise)]:
        p=float(exact[field])
        assert abs(num/n-p)<5*np.sqrt(p*(1-p)/n)
        print(field,'independent simulations',num/n,'versus integral',p)
    def stats(k,name):
        row=next(r for r in tbl if r['prior']==name and int(r['k'])==k and float(r['floor'])==.01)
        return np.array([float(row[s]) for s in ('tail','diff','level')])
    for name in ('log','linear'):
        assert np.max(abs(stats(4,name)-stats(8,name)))<.001
    print('Grid weights with all late fluxes hidden, independent joint solve and quadrature checks passed')


if __name__=='__main__':
    test()
