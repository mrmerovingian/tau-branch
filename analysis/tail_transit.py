"""Regular infinite tails in the local collapse solver, with an independent z chart."""
import math
import os
import subprocess
import tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from transit import ROOT, K, N, before, rk, run, save, describe, interp
from tails import START, M0, ENERGIES, gravity, horizon, metric

REGULAR = (4,6,8)


def compact(k,energy,steps=8192):
    """z=exp(-g_c*(v-v_a)). At z=0 the incident light has v=+infinity."""
    assert k>=4
    yc,g=horizon(M0+energy)
    y0,_,b0,_,_=before(1.60-START)
    coefficient=energy*math.prod(k+i for i in range(5))/24
    def rate(z):
        return coefficient*z**(k-2)*(1-z)**4
    def rhs(z,state):
        m,y,u,gamma,V,dose=state
        p=gamma-z*u
        if z==0:
            # (gravity(Y,M)-g_c)/z, using dM/dz=0 at z=0.
            slope=(-10*K/yc**6+2*(M0+energy)/yc**3)*(-u*gamma/g)
        else:
            slope=(gravity(y,m)-g)/z
        return (-z*rate(z), -u*p/g, u*slope/g,
                rate(z)/(u*y), -u/(g*y), -rate(z)*y/u)
    state=(M0,y0,b0,1.,START,0.)
    points=[]
    residual=0.
    for j in range(steps+1):
        z=1-j/steps
        m,y,u,gamma,V,dose=state
        assert u>0 and gamma>0
        residual=max(residual,abs(metric(y,m)-z*u*(2*gamma-z*u)))
        W=g*rate(z)*(y/u)**2
        points.append((V,W))
        if j<steps:
            state=rk(rhs,z,state,-1/steps)
    assert abs(y-yc)<2e-11 and abs(m-M0-energy)<1e-12 and residual<1e-11
    return points,dict(k=k,energy=energy,vc=V,gamma_c=gamma,integral=dose,
                       residual=residual,mass_error=m-M0-energy)


def measure(exe,path,meta,kind,n):
    k,e=meta['k'],meta['energy']
    def integrate(sign):
        return run(exe,.08,meta['integral'],sign,n,
                   alpha=0. if kind=='test_field' else 1e-6,
                   join=.82 if kind=='early' else .86,profile=path,detach=1.42 if kind=='cut' else 1.46)
    pos=integrate(0 if kind=='blank' else 1)
    waves=[]
    if kind=='pair':
        neg=integrate(-1)
        for a,b in zip(pos,neg,strict=True):
            assert all(a[key]==b[key] for key in ('As','hs','gs','A0','h0','T','F4'))
            assert all(a[key]==-b[key] for key in ('inner','outer','phi0','pi0','Y'))
            if a['F4']>0:
                waves.append(dict(k=k,energy=e,eta=a['eta'],time=a['T'],Y1=a['Y'],Y0=b['Y']))
    if kind=='blank':
        assert all(r['Y']==r['pi0']==r['outer']==0 for r in pos)
    join=.82 if kind=='early' else .86
    summary=describe(pos,.08,meta['integral'],n,join)
    for key in ('b_end','duration','dose'):
        del summary[key]
    def at_c(key):
        return interp(pos,meta['vc'],key,'vs')
    result=dict(**meta,control=kind,**summary,
                b_error=at_c('gs')-at_c('hs')*at_c('As'),
                gamma_error=at_c('gs')-meta['gamma_c'],cone=pos[-1]['cone'])
    print(k,e,kind,n,'peak',summary['peak'],'b',result['b_error'],flush=True)
    return result,waves


def main():
    with tempfile.TemporaryDirectory(prefix='tau-tail-') as tmp:
        exe=Path(tmp)/'transit'
        subprocess.run([os.environ.get('CXX','c++'),'-std=c++17','-O3',
                        ROOT/'analysis/transit.cpp','-o',exe],check=True)
        jobs=[]
        for k in REGULAR:
            for e in ENERGIES:
                path=Path(tmp)/f'{k}-{e}.txt'
                points,meta=compact(k,e)
                path.write_text(''.join(f'{v:.17g} {w:.17g}\n' for v,w in points))
                jobs.append((exe,path,meta,'pair',N))
                if e==ENERGIES[-1]:
                    for kind,n in (('mesh',800),('mesh',1600),('blank',N),
                                   ('test_field',N),('early',N),('cut',N)):
                        jobs.append((exe,path,meta,kind,n))
        with ThreadPoolExecutor(max_workers=4) as pool:
            results=list(pool.map(lambda job:measure(*job),jobs))
    save('tail-transit.csv',[s for s,_ in results])
    save('tail-wave.csv',[row for _,w in results for row in w])


if __name__=='__main__':
    main()
