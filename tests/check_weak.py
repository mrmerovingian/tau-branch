"""Independent tests for characteristic continuation, a free clock and post-only detection."""
import csv
import math
import sys
from pathlib import Path
from statistics import NormalDist

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'analysis'))
from weak import DATA, GAMMA, detector, THRESHOLD
from transit import K, rk
from tails import M0, horizon


def table(name):
    with (DATA/(name+'.csv')).open() as f:
        return [{k:v if k in ('mode','model') else float(v) for k,v in r.items()}
                for r in csv.DictReader(f)]


def close(a,b,err=2e-9):
    assert math.isclose(a,b,rel_tol=err,abs_tol=1e-32),(a,b)


def edge_check(p):
    # Series at t=delta in dimensionless variable s=|V|/delta.
    delta=p['F0']/GAMMA
    beta=p['beta']
    q=4*math.pi*(p['chi_v0']/GAMMA)**2
    def basis(j):
        a,b,c=1,j,1
        for n in range(1,10):
            exponent=2*beta*n+j
            c*=-q/(exponent*(exponent-1))
            a+=c
            b+=c*exponent
        return a,b
    f,df=basis(0)
    g,dg=basis(1)
    close(f*dg-g*df,1)
    close(p['Rc'],dg*p['R0']-g*delta*p['Z0']/2)
    close(p['Zc'],f*p['Z0']-2*df/delta*p['R0'],1e-8)


def check():
    rows=table('weak')
    profiles=table('weak-paths')
    detectors=table('weak-detector')
    bounds=table('weak-focus')
    assert (len(rows),len(profiles),len(detectors),len(bounds))==(177,7956,324,502)
    for r in rows:
        assert r['min_R']>.9 and r['end_clock']>.022 and r['crossing']>0
        assert 0<r['V_end']<.24 and -16<r['U_end']<-14
        q=2*r['beta']-1
        energy=r['chi_v0']**2/(r['F0']*GAMMA*q)
        close(r['energy'],energy*(1-(1-q/3)*r['core']**q))
        if not r['core']:
            edge_check(r)
        if r['res']==4:
            assert r['jump']<1.7e-6 and r['C_V']<4e-4 and r['C_U']<8e-5
    base=[r for r in rows if r['sign']==1 and r['P0']==1 and not r['core']]
    key=lambda p:(p['model'],p['cut'],p['beta'],p['mode'])
    fine={key(r):r for r in base if r['res']==4}
    assert len(fine)==36
    for k,f in fine.items():
        a,b,c=[r for r in base if key(r)==k]
        assert [x['res'] for x in (a,b,c)]==[1,2,4]
        assert a['jump']>3.8*b['jump']>3.8**2*c['jump']
        assert a['C_V']>b['C_V']>c['C_V'] and a['C_U']>b['C_U']>c['C_U']
        close(b['mu'],c['mu'],7e-7)
        close(b['r_end'],c['r_end'],3e-7)
        rev=next(p for p in rows if key(p)==k and p['sign']==-1)
        assert rev['Y_end']==-f['Y_end'] and rev['r_end']==f['r_end']
        core=[r for r in rows if key(r)==k and r['core']>0]
        if core:
            assert len(core)==4
            assert all(l['Zc']<r['Zc']<=f['Zc'] for l,r in zip(core,core[1:]))
            assert abs(core[-1]['mu']/c['mu']-1)<.001
    # Independent radial geodesic in the zero-field static metric.
    blank=next(r for r in rows if r['model']=='blank')
    assert blank['Y_end']==blank['mu']==0 and blank['error']==.5
    x=(horizon(M0)[0],-.5)
    for i in range(220):
        x=rk(lambda t,y:(y[1],2*K/y[0]**5-M0/y[0]**2),i*.0001,x,.0001)
    close(blank['r_end'],x[0],3e-8)
    for m,v in [('directed',1480),('sheet',870)]:
        points=[r for r in bounds if r['model']==m]
        assert next(p['v'] for p in points if p['max_affine']<.24)==v
        for p in points:
            close(p['max_affine']*p['Z'],2*p['R'])
    for i in range(0,len(profiles),221):
        path=profiles[i:i+221]
        assert all(key(r)==key(path[0]) for r in path)
        assert path[0]['T']==0 and path[-1]['T']==.022
        for a,b in zip(path,path[1:]):
            assert b['U']>a['U'] and b['V']>a['V'] and b['T']>a['T']
            speed=(b['U']-a['U'])*(b['V']-a['V'])/(b['T']-a['T'])**2
            assert abs(speed*(a['E']+b['E'])/2-1)<.0002
    # Constant input has exact one-sample error and exponential memory.
    ctrl=detector([1.]*201,.01,.02)
    close(ctrl['error'],NormalDist().cdf(-math.sqrt(.02*math.tanh(1)/.004)))
    close(ctrl['memory'],math.exp(-2))
    assert detector([0.]*201,.01,.02)['TV']==0
    for d in detectors:
        assert .49<d['ideal_error']<=d['error']+1e-11
        assert 0<d['N95']<=d['ideal_N95']<.004
        close(d['snr']*math.sqrt(.004/d['N95']),THRESHOLD)
        close(d['TV'],math.erf(d['snr']/math.sqrt(2)))
    print('Checked 177 solutions, matching, smoothing, clocks and 324 readouts.')


if __name__=='__main__':
    check()
