"""Independent controls for the homogeneous geometry and the backreacting pulse."""
import csv
import math
import sys
from decimal import Decimal as D, localcontext
from pathlib import Path

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'analysis'))
import certify_dec as proof
from dec import beam,evolve


def table(name):
    with (ROOT/'data'/('dec-'+name+'.csv')).open() as f:
        return [{k:D(v) for k,v in row.items()} for row in csv.DictReader(f)]


def bounds():
    with (ROOT/'data/dec-bounds.csv').open() as f:
        supplied={r['quantity']:r['bound'] for r in csv.DictReader(f)}
    computed={**proof.causal(),**proof.slab()}
    assert supplied=={k:proof.exact(v,k.endswith('_lower')) for k,v in computed.items()}
    return {k:D(v) for k,v in supplied.items()}


def background(b):
    event,=table('events')
    rows=table('background')
    h=.8
    q=.9999
    s=1.02
    ko=2-4*q/(3*s)
    lam=q/(3*s**4)
    assert abs((ko/s+lam*s*s)-(2/s-q/s**2))<1e-14
    assert abs((-ko/s**2+2*lam*s)-(-2/s**2+2*q/s**3))<1e-14
    assert rows[120]['r']==event['bounce'] and rows[120]['sec']<0
    for i,row in enumerate(rows):
        r=float(row['r'])
        V=2/r-q/r**2 if r<=s else ko/r+lam*r**2
        assert abs(V+float(row['f'])-1)<1e-10
        assert abs(3*V/r**2-float(row['rho']))<1e-9
        assert row['rho']>abs(row['p']) and row['nec']>0
        assert not i or rows[i-1]['eta']<row['eta']
    # Integrate using reciprocal radius by midpoint rule, independently of the solver.
    N=20000
    total=math.acos((1-h*s)/math.sqrt(1-h*q))/math.sqrt(h)
    ys=((i+.5)/(N*s) for i in range(N))
    total+=math.fsum(1/math.sqrt(lam+ko*y**3-h*y**2) for y in ys)/(N*s)
    assert b['eta_final_lower']<total<b['eta_final_upper']
    assert abs(total-float(event['eta_infty']))<1e-8
    assert event['eta_entry']<-event['eta_plus']<event['eta_deposit1']<event['eta_deposit0']<event['eta_arrival']<0
    assert b['latest_start_upper']<D('2.31')<D('2.35')<b['earliest_end_lower']
    for i in (19,25,35,45,650,1000):
        a=D(i)/1000
        _,r,p,L,z,g,J,q0,G=beam(a)
        assert abs(p*p+D('.8')-2/r+q0/r**2)<D('1e-40')
        assert abs(L*g-r)<D('1e-40') and abs(g*J+D('.8')*a)<D('1e-40')
        assert p<D('-.02') and abs(p)<D('.448')


def pulse(b):
    runs=table('pulse')
    profiles=table('profile')
    assert len(runs)==12 and len(profiles)==434
    for row in runs+profiles:
        assert row['dec_margin']>D('.05')
        for name,limit in [('DA','DA'),('DP','DP'),('Dk','DK'),('Dq','aG'),('De','De'),('delta_q','delta_q')]:
            assert abs(row[name])<=b[limit]
    for row in runs:
        share=row['noise'] if row['bit'] else 1-row['noise']
        scale=row['mass']*D('1e16')*share
        assert scale*b['signal_lower']<=row['low']<=row['signal']<=row['high']<=scale*b['signal_upper']
        assert D('1.014')<row['surface']<D('1.015')
    for r in profiles:
        assert r['P']<0 and r['delta_q']>=0
        assert abs(r['deficit'])<b['delta_Gamma']
        assert abs(r['deficit']*(2*beam(r['a'])[5]-r['deficit'])-r['delta_e']*r['a']**2)<D('1e-33')
        if r['a']==D('.035'):
            assert r['deficit']==runs[4+int(r['bit'])]['signal']
    assert runs[6]['low']*D('1e15')-1>3>runs[7]['high']*D('1e15')+1
    assert all(runs[8][k]==runs[9][k] for k in runs[8] if k!='bit')
    assert runs[10]['signal']==0 and abs(2*runs[11]['signal']-runs[2]['signal'])<D('1e-29')
    assert abs(runs[4]['signal']-runs[2]['signal'])<abs(runs[2]['signal']-runs[0]['signal'])/8
    assert abs(runs[4]['match_error'])<abs(runs[2]['match_error'])/10<abs(runs[0]['match_error'])/100
    repeat=evolve(0,1)
    center=next(p for p in repeat if p['a']==D('.035'))
    assert abs(center['deficit']-runs[0]['signal'])<D('1e-34')


if __name__=='__main__':
    with localcontext() as ctx:
        ctx.prec=46
        b=bounds()
        background(b)
        pulse(b)
    print('DEC checks passed: geometry, 23 rational bounds, 12 runs, 434 profile points, 46-digit control.')
