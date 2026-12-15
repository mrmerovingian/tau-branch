"""Independent linear characteristic diamonds and nonlinear convergence checks."""
from csv import DictReader
from math import ceil, sin
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'analysis'))
import focusing as bg
from raycone import CASES, AMPS


def rows(name):
    with (ROOT/'data'/(name+'.csv')).open() as f:
        return [{k:float(v) for k,v in r.items()} for r in DictReader(f)]


def diamonds(n):
    # v = xi + t - xi_left, w = 2t - v, t = eta + .2.
    # 4 Psi_vw = (1 + a''/a) Psi. Columns in v, histories in k = (v+w)/dx.
    d = bg.ELL/n
    size = ceil(1.6/d)
    z = (1.,0.,0.,0.,0.)
    for i in range(4000):
        z = bg.advance(-i/20000, z, -1/20000)
    ri = z[0]
    kappa = [0.]
    rs = [ri]
    for j in range(1,size+1):
        t = (j-1)*d/2-.2
        z = bg.advance(t,z,d/2)
        r,b = z[:2]
        c,dc = bg.profile(t+d/2)
        kappa.append(d*d/4*(2+2*(b/r-c)**2-dc-c*c-.01*r**4))
        rs.append(r)
    prev = [0.]*(size+1)
    answer = []
    for j in range(1,29*n//32+1):
        x = (j-.5)/n
        xi = 1.18+bg.ELL*(x-1)
        f = bg.step(4*min(x,1-x))[0]
        # Symmetric first half diamond from Psi=0 on v+w=0.
        cur = [0., .5*d*f*sin(1.18)**2/(sin(xi)*ri**2)]
        for k in range(1,size):
            a = (prev[k]+cur[k])*.5
            cur.append(2*a-prev[k-1]+kappa[k]*a)
        if j in (n//2,29*n//32):
            def chi(k):
                return cur[k]*rs[k]/sin(1.18+d*(j-n-k/2))
            u = size-1.6/d
            answer.append(chi(size)*(1-u)+u*chi(size-1))
        prev = cur
    return answer


def main():
    grid = rows('raycone-grid')
    assert len(grid)==len(CASES)
    for case, r in zip(CASES,grid):
        assert tuple(r[k] for k in ('amp','m','pad','ref')) == case
        assert r['minR']>.50 and r['minT']>.71 and r['D']>6.e-7
        assert r['back']<=1+1e-10 and r['edge']<=1+1e-10
        for k in ('chi','chi29'):
            assert r[k]>0
        if case[0]<0:
            assert all(r[k]==0 for k in r if k.startswith('diff_'))
        if case[2:]!=(3,1):
            assert r['diff_fast']<1e-8 and r['diff_chi']<2.e-10
        if case[1]==256:
            assert r['diff_fast']<.007 and r['diff_chi']<2e-9
    paths = rows('raycone')
    for a in AMPS:
        group = [x for x in paths if x['amp']==a]
        assert len(group)==441
        assert all(x['chi']>0 and x['chi29']>0 for x in group[1:])
        assert any(x['plus']<0 and x['minus']<0 for x in group)
        assert group[-1]['minus']>0 and group[-1]['plus']>0
        for m in (128,256):
            match = [r for r in grid if (r['amp'],r['m'],r['pad'],r['ref'])==(a,m,3,1)]
            if match:
                r = match[0]
                assert (r['fast']>1.002)==(a>=2.e-7)
                prev = next(x for x in grid if x['amp']==a and x['m']==m//2)
                for k in ('perr','re','te','we','qe'):
                    assert r[k]*8<prev[k]
    linear = next(r for r in grid if r['amp']==1e-10 and r['m']==256)
    err = []
    for n in (64,128):
        sol = diamonds(n)
        err.append(max(abs(x-linear[k]) for x,k in zip(sol,('chi','chi29'))))
        print('linear diamonds',n,sol,'max discrepancy',err[-1])
    assert err[1]<err[0]/2 and err[1]<2e-8
    print('24 runs, five constraints, two linear rays and sign reversal OK')


if __name__=='__main__':
    main()
