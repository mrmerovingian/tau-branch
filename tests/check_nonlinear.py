"""Constraints, signed controls, converging runs, map and independent invariants."""
import csv
import math
from pathlib import Path
from statistics import NormalDist

ROOT=Path(__file__).resolve().parents[1]
D=4*math.pi/3
K=2.13


def load(name):
    with (ROOT/'data'/('nonlinear'+name+'.csv')).open() as f:
        return [{k:v if k=='model' else float(v) if v else None
                 for k,v in r.items()} for r in csv.DictReader(f)]


def close(a,b,tol=2e-9):
    assert math.isclose(a,b,rel_tol=tol,abs_tol=0), (a,b)


def main():
    cases,paths,grid=(load(name) for name in ('','-paths','-map'))
    assert (len(cases),len(paths),len(grid))==(16,3372,12322)
    for p in paths:
        assert all(math.isfinite(x) for k,x in p.items() if k!='model')
        r,F,phi,u,v=(p[k] for k in ('r','F','phi','chi_u','chi_v'))
        B=1-D*phi**2
        assert B>.99 and r>1.4 and F>0
        R=r*math.sqrt(B)
        m=R/2*(1+4*p['R_u']*p['R_v']/F)
        close(p['m_E'],m)
        close(p['m_J'],r/2*(1+4*(p['R_u']+D*phi*R*u)*(p['R_v']+D*phi*R*v)/F))
        close(p['Z'],-2*p['R_v']/F)
        W=48*B**2*(m/R**3-2*K*B/R**6-2*D*u*v/F)**2
        assert abs(math.log10(W)-p['log_W'])<1e-7
        if p['model']=='blank':
            assert phi==u==v==p['delta_R']==p['delta_sigma']==0 and p['Z']==1
            close(m+K/(2*r**3),K/2)
            close(W,48*(K/(2*r**3)-5*K/(2*r**6))**2,1e-7)
    with (ROOT/'data/scatter-paths.csv').open() as stream:
        previous={(p['model'],float(p['v'])):p for p in csv.DictReader(stream)}
    for model in ('directed','sheet'):
        series=[p for p in cases if p['model']==model]
        pair=[p for p in series if p['h']==.05]
        assert len(pair)==2 and {p['sign'] for p in pair}=={-1,1}
        a,b=pair
        for k in a:
            if k in ('sign','chi_u','chi_v','phi'):
                assert a[k]==-b[k]!=0
            else:
                assert a[k]==b[k]
        assert 2.8<a['p_v']<3.1 and .070<a['slope_W']<.071
        refine=sorted((p for p in series if p['h_edge']==.05 and p['sign']==1),key=lambda x:-x['h'])
        assert [p['h'] for p in refine]==[.2,.1,.05]
        for k in ('balance','C_u','C_v','late_u','late_v'):
            assert refine[-1][k]<1e-5
            for x,y in zip(refine,refine[1:]):
                assert 3.9<x[k]/y[k]<4.1
        x,y,z=[p['phi'] for p in refine]
        assert 3.9<(x-y)/(y-z)<4.1
        widths=[p for p in series if p['h_edge']==.1]
        assert {p['L'] for p in widths}=={32,64,96}
        if model=='directed':
            assert min(p['m_E'] for p in widths)<0<max(p['m_E'] for p in widths)
        assert max(abs(p['log_W']-a['log_W']) for p in series)<.0001
        points={(p['U'],p['v']):p['psi'] for p in grid if p['model']==model}
        assert list(points)==[(i,j) for i in range(-60,1) for j in range(0,201,2)]
        for U in (-32,-16,0):
            ray=[p for p in paths if p['model']==model and p['U']==U]
            assert [p['v'] for p in ray]==list(range(0,2801,10))
            if U==0:
                # Compare the same physical wave and derivative on the old ray.
                for p in ray[100:211]:
                    old=previous[model,p['v']]
                    B=1-D*p['phi']**2
                    psi_v=p['r']*p['chi_v']+p['phi']*p['R_v']/math.sqrt(B)
                    close(p['r']*p['phi'],float(old['inner']),2e-7)
                    close(psi_v,float(old['inner_d']),4e-8)
            for p in ray[:21]:
                close(points[U,p['v']],p['r']*p['phi'])
            assert ray[-1]['log_W']>107 and ray[-1]['Z']>1e46
            assert all(x['log_W']<y['log_W'] for x,y in zip(ray[200:],ray[201:]))
            assert all(x['Z']<=y['Z']*(1+1e-10) for x,y in zip(ray,ray[1:]))
            # Check the leading mixed contribution to the Weyl invariant.
            p=ray[-1]
            leading=48*((1-D*p['phi']**2)*2*D*p['chi_u']*p['chi_v']/p['F'])**2
            assert abs(math.log10(leading)-p['log_W'])<1e-8
    stress=next(p for p in cases if p['model']=='stress')
    weak=next(p for p in cases if p['model']=='directed' and p['h']==.05)
    ratio=(stress['phi']/stress['eps'])/(weak['phi']/weak['eps'])
    assert 1.002<ratio<1.003 and -.044<stress['delta_sigma']<-.043
    assert .01082<.004*NormalDist().inv_cdf(.95)**2<.01083
    print('16 evolutions, sign reversal, constraints, mass balance, Weyl scalar, grid and noise threshold OK')


if __name__=='__main__':
    main()
