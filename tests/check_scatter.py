"""Convergence, zero frequency transmission, and null constraint checks."""
import csv
import math
import sys
from pathlib import Path

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'analysis'))
from scatter import K, M0, R0, gravity, metric, rk, solve_ray


def table(name):
    with (ROOT/'data'/(name+'.csv')).open() as stream:
        return [{k:v if k=='model' else float(v) for k,v in row.items()}
                for row in csv.DictReader(stream)]


def transfer(h):
    # d=v-u. Integrate lapse rather than subtracting nearly equal terms.
    def rhs(d,z):
        r,f,H,p=z
        return f/2,-gravity(r,M0)*f,p,f*K*(r**-3-5*r**-6)*H/4
    z=(R0,metric(R0,M0),0.,0.)
    for _ in range(round(500/h)):
        z=rk(rhs,0,z,-h)
    z=(*z[:2],1.,0.)
    for _ in range(round(1000/h)):
        z=rk(rhs,0,z,h)
    return z[3]


def check():
    coefficient=transfer(.1)
    assert abs(coefficient-transfer(.2))<1e-11 and .01389<coefficient<.01391
    summary=table('scatter')
    path=table('scatter-paths')
    assert len(summary)==9 and len(path)==876
    for name in ('directed','sheet'):
        cases=[r for r in summary if r['model']==name and r['N']==1600]
        assert {r['h'] for r in cases}=={.1,.05,.025}
        fine=next(r for r in cases if r['h']==.025)
        for r in cases:
            assert abs(r['p_late']-3)<.07 and abs(r['p_late']-3)<abs(r['p_early']-3)
            assert abs(r['p_inner_d']-3)<.2
            for key in ('outer2000','incoming2000','v_radial','v_focus'):
                assert abs(r[key]/fine[key]-1)<.0001
            assert 500<r['v_radial']<r['v_focus']<1500
        if name=='directed':
            for r in summary:
                if r['model']=='sheet':continue
                assert abs(r['incoming2000']/fine['incoming2000']-1)<.004
                assert abs(r['v_focus']-fine['v_focus'])<.1
        rows=[r for r in path if r['model']==name]
        assert all(a['excess']<=b['excess'] for a,b in zip(rows,rows[1:]))
        assert all(r['q']>0 and abs(r['d_radius'])<1e-12 for r in rows)
        assert rows[0]['excess']<1<rows[-1]['excess']
        ratios=[]
        for v in (1000,1500,2000):
            r=next(r for r in rows if r['v']==v)
            ratios.append(r['inner_d']/r['outer'])
        assert 0<ratios[0]<ratios[1]<ratios[2]<coefficient and ratios[-1]>.88*coefficient
    dummy=[(j/10,0,0,0,0) for j in range(501)]
    assert all(p[6]==p[7]==p[8]==0 for p in solve_ray(dummy))
    demo=[(j/10,0,0,math.sin(j/10),math.cos(j/10)) for j in range(501)]
    assert all(x[5:]==y[5:] for x,y in zip(solve_ray(demo),solve_ray(demo,-1e-6)))
    print(f'Хвост, фокусировка и сходимость проверены. Передача при нулевой частоте {coefficient:.9f}.')


if __name__=='__main__':
    check()
