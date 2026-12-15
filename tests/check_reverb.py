"""Independent check of the optical/IR likelihoods by scalar OU smoothing.

Standard library by default. --draws additionally uses NumPy to replay the
independent, instantaneous and selected injected-lag experiments.
"""
import csv
import math
import sys
from pathlib import Path

DATA = Path(__file__).resolve().parents[1] / 'data'
GRID = range(-600, 601, 10)
N = 32767


def read(stem):
    with (DATA / (stem + '.csv')).open(encoding='ascii', newline='') as f:
        return list(csv.DictReader(f))


def same(actual, expected):
    assert math.isclose(float(actual), expected, abs_tol=1e-8, rel_tol=1e-10), (actual, expected)


def posterior(opt, queries, tau=300., raw=False, trend=False):
    # Filter the driver and the responses to nuisance regressors at the
    # optical epochs, then smooth backwards over both observations and queries.
    observed = {float(r['mjd']):r for r in opt}
    assert len(observed) == len(opt)
    t = sorted(observed.keys() | set(queries))
    ax = .16 if opt[0]['band']=='g' else .08
    p = 1.
    m = [0.,0.,0.]
    a=b=c=d=e=0.
    steps = []
    for i,u in enumerate(t):
        if i:
            f = math.exp((t[i-1]-u)/tau)
            q = 1 - f*f*(1-p)
            steps[-1].extend([f,q,p*f/q])
            p,m = q,[f*v for v in m]
        if u in observed:
            r = observed[u]
            s = p + (float(r['err'])**2+.03**2)/ax**2
            err = [(float(r['raw' if raw else 'mag'])-19)/ax-m[0],1-m[1],(u-59000)/1000-m[2]]
            y,i0,i1 = err
            a+=i0*i0/s
            b+=i0*i1/s
            c+=i1*i1/s
            d+=i0*y/s
            e+=i1*y/s
            m = [w+p*v/s for w,v in zip(m,err)]
            p *= 1-p/s
        steps.append([p,m])
    # Flat level (and optional slope) after whitening. Equivalent to taking
    # contrasts, including the uncertainty in the nuisance coefficients.
    aa,ab,bb = (1/a,0.,0.) if not trend else (c/(a*c-b*b),-b/(a*c-b*b),a/(a*c-b*b))
    loc = set(queries)
    keep = {}
    prod = 1.
    for u,step in zip(reversed(t),reversed(steps)):
        p,m = step[:2]
        if len(step)>2:
            f,q,j = step[2:]
            p += j*j*(pnext-q)
            m = [v+j*(z-f*v) for v,z in zip(m,mnext)]
            prod *= j
        if u in loc:
            keep[u] = p,m,prod
        pnext,mnext = p,m

    def mean(u):
        y,h,k = keep[u][1]
        return y-h*(aa*d+ab*e)-k*(ab*d+bb*e)

    def cov(u,v):
        if u>v:
            u,v=v,u
        _,(_,h,k),pu = keep[u]
        pv,(_,l,r),qv = keep[v]
        return pv*pu/qv + h*(aa*l+ab*r)+k*(ab*l+bb*r)

    return mean,cov


def forecast(filtering, visits, band, lag, mix, rho=.8, tau=300., floor=.04):
    times = [float(r['mjd']) for r in visits]
    error = [floor**2 + math.pi/2 * float(r['err'+band[-1]])**2 / int(r['n']) for r in visits]
    if filtering:
        mu,k = filtering
        pts = [[u-lag,u] if mix else [u-lag] for u in times]
        w = rho/(math.sqrt(2+2*math.exp(-abs(lag)/tau)) if mix else 1)
        m = [.16*w*sum(mu(a) for a in p) for p in pts]
    else:
        rho=0
        m=[0.]*len(times)
    values=[]
    for i,u in enumerate(times):
        row=[]
        for j,v in enumerate(times):
            h = (1-rho**2)*math.exp(-abs(v-u)/tau)
            if filtering:
                h += w*w*sum(k(a,b) for a in pts[i] for b in pts[j])
            row.append(.16**2*h + (error[i] if i==j else 0))
        values.append(row)
    return m,values


def project(law, trend=False, times=None, base=False):
    # Independent adjacent differences, optionally followed by
    # differences of consecutive slopes. For replay use the original basis.
    m,c=law
    def diff(x):
        y=[x[i] - x[0 if base else i-1] for i in range(1,len(x))]
        if trend:
            y=[v*1000/(t-s) for v,t,s in zip(y,times[1:],times)]
            y=[a-b for a,b in zip(y[1:],y)]
        return y
    return diff(m),[diff(row) for row in zip(*(diff(r) for r in c))]


def density(law, visits, band, raw=False, trend=False, chisq=False):
    times=[float(r['mjd']) for r in visits]
    m,c=law
    z=[float(r[('raw' if raw else 'w')+band[-1]])-v for r,v in zip(visits,m)]
    z,c=project((z,c),trend,times)
    value=0.
    for j in range(len(z)):
        pivot=c[j][j]
        assert pivot>0
        term=z[j]**2/pivot
        value+=term if chisq else -.5*(math.log(pivot)+term)
        for i in range(j+1,len(z)):
            w=c[i][j]/pivot
            z[i]-=w*z[j]
            for k in range(j+1,i+1):
                c[i][k]-=w*c[k][j]
    return value


def replay(seed, laws, scan, summary):
    import numpy as np
    # No polynomial expansion. Evaluate whitened residuals directly.
    means, covs = zip(*(project(law,base=True) for law in laws))
    L = np.linalg.cholesky(covs)
    whitener=np.linalg.inv(L)
    const=-np.log(np.diagonal(L,axis1=1,axis2=2)).sum(axis=1)
    rng=np.random.Generator(np.random.PCG64(seed))
    def experiment(i, full=True):
        y=means[i]+rng.standard_normal((N,12))@L[i].T
        if not full:
            return
        scores=np.empty((N,len(laws)))
        for j,m in enumerate(means):
            z=(y-m)@whitener[j].T
            scores[:,j]=const[j]-.5*np.einsum('ij,ij->i',z,z)
        return scores[:,:-1]-scores[:,[-1]]
    ind=experiment(-1).max(axis=1)
    same(summary['p_ind'],(1+np.sum(ind>=float(summary['score'])))/(N+1))
    zero=experiment(60)
    null=np.sort(zero.max(axis=1)-zero[:,60])
    for i,t in enumerate(GRID):
        if t not in (0,180,240,260,340):
            experiment(i,False)
            continue
        sims=experiment(i)
        fit=zero if not t else sims
        diff=fit.max(axis=1)-fit[:,i]
        row=scan[i]
        observed=float(summary['score'])-float(row['score'])
        same(row['p'],(1+np.sum(diff>=observed))/(N+1))
        err=np.abs(np.asarray(GRID)[fit.argmax(axis=1)]-t)
        same(row['alias'],(err>=180).mean())
        same(row['hit'],(err<=30).mean())
        same(row['power'],(sims.max(axis=1)-sims[:,60] > null[-int(.05*(N+1)/8)]).mean())


def main():
    optical,ir=read('epochs-days'),read('infrared')
    absolute=[]
    keys=[(n,b,k) for n in ('J1028+2351','J1053+3024') for b in 'gr' for k in ('W1','W2')]
    for mix,stem in enumerate(['reverb','reverb-mix']):
        profiles,summary=read(stem),read(stem+'-summary')
        assert len(profiles)==8*len(GRID) and len(summary)==8
        for i,(name,b,k) in enumerate(keys):
            def match(r):
                return (r['name'],r['optical'],r['ir'])==keys[i]
            opt=[x for x in optical if x['name']==name and x['band']==b and x['mag']]
            dates=[float(x['mjd']) for x in opt]
            visits=[x for x in ir if x['name']==name and int(x['visit'])>=9]
            times=[float(x['mjd']) for x in visits]
            scan=[r for r in profiles if match(r)]
            s,=[r for r in summary if match(r)]
            assert [int(r['lag']) for r in scan]==list(GRID)
            assert int(s['draws'])==N and int(s['n_optical'])==len(opt) and int(s['n_ir'])==len(visits)==13
            independent=forecast(None,visits,k,0,False)
            offset=density(independent,visits,k)
            laws=[]
            for t,row in zip(GRID,scan):
                shifted=[u-t for u in times]
                f=posterior(opt,shifted+times)
                law=forecast(f,visits,k,t,mix)
                laws.append(law)
                same(row['score'],density(law,visits,k)-offset)
                assert int(row['near'])==sum(min(abs(x-y) for x in dates)<=30 for y in shifted)
                assert int(row['inside'])==sum(min(dates)<=y<=max(dates) for y in shifted)
                for field in ('p','hit','power','alias'):
                    v=float(row[field])
                    assert 0<=v<=1 and (field!='p' or v>0)
                    assert abs(v*(N+(field=='p'))-round(v*(N+(field=='p'))))<1e-6
                assert float(row['hit'])+float(row['alias'])<=1+1e-10
            best=max(scan,key=lambda r:float(r['score']))
            assert s['best']==best['lag'] and s['score']==best['score'] and float(best['p'])==1
            assert s['p_zero']==scan[60]['p'] and s['zero_alias']==scan[60]['alias']
            if '--draws' in sys.argv:
                replay(39000+i,laws+[independent],scan,s)
            if not mix:
                absolute.append(density(laws[60],visits,k,chisq=True))
                variants={r['variant']:r for r in read('reverb-checks') if match(r)}
                assert len(variants)==20
                for j,v in enumerate(visits):
                    rest=visits[:j]+visits[j+1:]
                    def drop(law):
                        m,c=law
                        return m[:j]+m[j+1:],[r[:j]+r[j+1:] for r in c[:j]+c[j+1:]]
                    scores=[density(drop(z),rest,k)-density(drop(independent),rest,k) for z in laws]
                    r=variants['drop'+v['visit']]
                    same(r['score'],max(scores))
                    assert int(r['best'])==GRID[scores.index(max(scores))]
                    same(r['gain'],max(scores)-scores[60])
                # Independently verify the reported peak height and gain for
                # each sensitivity law. For these cases only, check the peak
                # and zero, without repeating all 121 trial times.
                for label in ('short','long','weak','pure','noise','raw','trend'):
                    row=variants[label]
                    tau={'short':100,'long':900}.get(label,300)
                    rho={'weak':.5,'pure':1}.get(label,.8)
                    floor=.08 if label=='noise' else .04
                    raw,trend=label=='raw',label=='trend'
                    base=forecast(None,visits,k,0,False,tau=tau,floor=floor)
                    h0=density(base,visits,k,raw,trend)
                    for t in (0,int(row['best'])):
                        assert t in GRID
                        f=posterior(opt,[u-t for u in times],tau,raw,trend)
                        z=forecast(f,visits,k,t,False,rho,tau,floor)
                        score=density(z,visits,k,raw,trend)-h0
                        same(score,float(row['score'])-(0 if t else float(row['gain'])))
    assert (round(min(absolute),3),round(max(absolute),3))==(4.118,14.435)
    print('Instantaneous law, absolute residual chi^2 (12 df):', min(absolute), max(absolute))
    print('Validated 1,936 scores by independent OU smoothing, 104 visit deletions, '
          '56 sensitivity contrasts and 16 summaries.')
    if '--draws' in sys.argv:
        print('Replayed both nulls and injections at 180, 240, 260 and 340 days in all 16 profiles.')


if __name__=='__main__':
    main()
