"""Check all 16 decisions using dense conditioning and Gil-Pelaez inversion.

No import of the analysis code. Requires NumPy.
"""
import csv
from math import erf, exp, pi, sqrt
from pathlib import Path

import numpy as np


DATA = Path(__file__).resolve().parents[1] / 'data'


def read(stem):
    with (DATA/(stem+'.csv')).open(encoding='ascii', newline='') as f:
        return list(csv.DictReader(f))


def col(rows, name):
    return np.array([float(row[name]) for row in rows])


def kernel(a, b):
    return np.exp(-np.abs(np.subtract.outer(a,b))/300)


def predict(x, dates, band, lag, mix):
    # All optical measurements, projected off the constant by GLS.
    scale = {'g':.16, 'r':.08}[x[0]['band']]
    t, u = col(x,'mjd'), col(dates,'mjd')
    a = np.linalg.inv(scale**2*kernel(t,t)+np.diag(col(x,'err')**2+.03**2))
    v = a.sum(axis=1)
    p = a - np.outer(v,v)/v.sum()
    r = np.r_[u,u-lag] if mix else u-lag
    # Map the source values to the IR epochs, with fixed signal variance.
    g = np.tile(np.eye(13), (1,2 if mix else 1))
    h = g@kernel(r,r)@g.T
    g *= .16*.8 / np.sqrt(h.diagonal())[:,None]
    cross = scale*g@kernel(r,t)
    y = cross@p@(col(x,'mag')-19)
    err = .04**2 + pi/2*col(dates,'err'+band[-1])**2/col(dates,'n')
    cov = g@kernel(r,r)@g.T + (.6*.16)**2*kernel(u,u) + np.diag(err) - cross@p@cross.T
    d = np.diff(np.eye(13),axis=0)
    return d@y, d@cov@d.T


def probability(cls, t, means, covs):
    # P(log p1/p0 > 0 | class), evaluated under each separate law.
    inv = np.linalg.inv(covs)
    l = np.linalg.slogdet(covs)[1]
    r = np.linalg.cholesky(covs[cls])
    lam,q = np.linalg.eigh(r.T@(inv[0]-inv[1])@r)
    x,y = means[cls]-means
    c = (l[0]-l[1]+x@inv[0]@x-y@inv[1]@y)/2
    b = q.T@r.T@(inv[0]@x-inv[1]@y)
    f = 1-1j*t[:,None]*lam
    phi = np.exp(1j*c*t-.5*(np.log(f)+(t[:,None]*b)**2/f).sum(axis=1))
    assert abs(phi[-1])<1e-12
    return .5+(phi.imag/t).sum()*(t[1]-t[0])/pi


def check_pair(row, x, obs, profiles):
    ir,mix,lag = row['ir'],int(row['mix']),int(row['lag'])
    laws=[predict(x,obs,ir,u,mix) for u in (0,lag)]
    m,c=map(np.array,zip(*laws))
    observed=np.diff(col(obs,ir.lower()))
    def score(q,k):
        r=observed-q
        return -.5*(np.linalg.slogdet(k)[1]+r@np.linalg.solve(k,r))
    difference=score(*laws[1])-score(*laws[0])
    assert abs(difference-(profiles[lag]-profiles[0]))<2e-9
    # Separate midpoint quadratures of the two characteristic functions.
    t=(np.arange(8192)+.5)/256
    tv=probability(1,t,m,c)-probability(0,t,m,c)
    opt=(1+tv)/2
    assert abs(tv-float(row['tv']))<2e-9
    assert abs(opt-float(row['accuracy']))<2e-9
    lo,hi=map(float,(row['lo'],row['hi']))
    assert lo<opt<hi and hi-lo<3e-8
    delta=m[1]-m[0]
    v=c.mean(axis=0)
    w=np.linalg.solve(v,delta)
    aff=exp(-w@delta/8)*(np.linalg.det(c).prod()/np.linalg.det(v)**2)**.25
    linear=.5*(1+erf(w@delta/np.sqrt(w@c@w).sum()/sqrt(2)))
    top=(1+sqrt(1-aff*aff))/2
    assert abs(aff-float(row['affinity']))<1e-10
    assert abs(top-float(row['upper']))<1.1e-10
    assert abs(linear-float(row['linear']))<1.1e-10
    assert linear<lo<hi<top
    if mix:
        assert top<.95
    elif (row['name'],row['optical'],ir) in [('J1028+2351','r','W2'),('J1053+3024','g','W1')]:
        assert hi<.95
    else:
        assert linear>.95


def main():
    rows=read('echo-test')
    profiles=[read('reverb'),read('reverb-mix')]
    optical,visits=read('epochs-days'),read('infrared')
    assert len(rows)==16
    for name,lags in [('J1028+2351',(180,260)),('J1053+3024',(240,340))]:
        for band in 'gr':
            x=[r for r in optical if r['name']==name and r['band']==band and r['mag']]
            obs=[r for r in visits if r['name']==name and int(r['visit'])>=9]
            for ir,lag in zip(('W1','W2'),lags):
                def match(r):
                    return (r['name'],r['optical'],r['ir'])==(name,band,ir)
                for mix in (0,1):
                    row,=[r for r in rows if match(r) and int(r['mix'])==mix]
                    assert int(row['lag'])==lag
                    scores={int(r['lag']):float(r['score']) for r in profiles[mix] if match(r)}
                    check_pair(row,x,obs,scores)
    print('16 intervals checked by independent conditional laws and CDF inversion; 10 below 95%.')


if __name__=='__main__':
    main()
