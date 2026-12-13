"""Independent checks of the two charts, shell, and conditional readout."""
from pathlib import Path
import csv
from itertools import groupby
import math
import sys

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'analysis'))
from tails import ENERGIES, FAMILIES, SHELL, M0, metric, solve
from tail_transit import REGULAR, compact
from check_transit import receive


def table(name):
    with (ROOT/'data'/(name+'.csv')).open() as f:
        for r in csv.DictReader(f):
            yield {k:v if k=='control' else float(v) for k,v in r.items()}


def key(row):
    return row['k'],row['energy']


def exterior():
    ref={key(r):r for r in table('tails')}
    assert set(ref)=={(k,e) for e in ENERGIES for k in FAMILIES}
    counts=set()
    for (k,e),group in groupby(table('tail-paths'),key):
        counts.add((k,e))
        s=ref[k,e]
        rows=list(group)
        assert len(rows)==193 and rows[-1]['x']==48
        assert abs(metric(s['yc'],M0+e))<1.e-10
        assert s['constraint']<3e-12
        assert all(p['ratio']<=q['ratio'] and p['Gamma']>=q['Gamma']
                   for p,q in zip(rows,rows[1:]))
        assert all(r['R']>=s['yc']-1e-9 for r in rows)
        for r in rows:
            assert math.isclose(r['I'],2*r['L']/(r['radius']*r['b'])**2,rel_tol=5e-11)
        if k>1:
            assert 1<=s['ratio_end']<=1+2*e*(k+4)/((k-1)*s['yc']*abs(metric(SHELL,M0)))
        if k<=1 or (k==1.5 and e==1e-3):
            assert s['exit_x']>0
        else:
            assert s['exit_x']==-1
        # A finer v grid, including a run past the plotting interval.
        fine,_=solve(k,e,256,48)
        for name in ('V_end','gamma_end','I_end','ratio_end'):
            assert math.isclose(fine[name],s[name],rel_tol=2e-7,abs_tol=1e-128)
        if s['exit_x']>48:
            fine,_=solve(k,e,256,160)
        assert abs(fine['exit_x']-s['exit_x'])<3e-5
        if k>0:
            growth=math.log(rows[-1]['I']/rows[-5]['I'])
            assert abs(growth-(2-k))<1e-7
    assert counts==set(ref)
    for k,group in groupby(table('tail-bounds'),lambda r:r['k']):
        lo,hi=group
        assert lo['energy']<hi['energy'] and lo['gamma']>0>hi['gamma']
        assert solve(k,lo['energy'],256,104)[0]['gamma_end']>0
        assert solve(k,hi['energy'],256,104)[0]['gamma_end']<0
    return ref


def check():
    ref=exterior()
    summary=list(table('tail-transit'))
    pairs={key(r):r for r in summary if r['control']=='pair'}
    assert set(pairs)=={(k,e) for k in REGULAR for e in ENERGIES}
    assert len(summary)==27
    for r in summary:
        k,e=key(r)
        assert r['minG']>.5 and r['minB']>.99 and r['min_F4']>.47 and r['cone']<3.95
        assert abs(r['b_error'])<3e-9 and abs(r['gamma_error'])<2e-6
        assert r['residual']<1e-11 and abs(r['mass_error'])<1e-12
        if r['control']=='blank':
            assert r['peak']==r['incoming']==r['bounce_rate']==0
        elif r['control']=='pair':
            assert abs(r['vc']-ref[k,e]['V_end'])<1e-9
            assert abs(r['gamma_c']-ref[k,e]['gamma_end'])<1e-9
            assert r['cK']<.03 and r['ch']<.012 and r['cR']<2e-5
            points,d=compact(int(k),e,4096)
            assert abs(d['integral']-r['integral'])<2e-9
            assert points[0][1]==points[-1][1]==0
            assert all(a[0]<b[0] for a,b in zip(points,points[1:]))
            assert .9972<r['peak']<.9985
        else:
            diff=abs(r['peak']-pairs[k,e]['peak'])
            assert diff<{'mesh':8e-5,'test_field':1e-8,'early':1e-6,'cut':1e-10}[r['control']]
    widths=[]
    for scenario,group in groupby(table('tail-wave'),key):
        rows=list(group)
        assert len(rows)==3361 and rows[0]['time']==0
        assert all(r['Y1']==-r['Y0'] for r in rows)
        assert all(0<b['time']-a['time']<.001 for a,b in zip(rows,rows[1:]))
        assert max(r['Y1'] for r in rows)==pairs[scenario]['peak']
        first=next(i for i,r in enumerate(rows) if r['Y1']>.9)
        last=next(i for i in range(first,len(rows)) if rows[i]['Y1']<=.9)-1
        assert min(r['Y1'] for r in rows[:first])>-.0021
        widths.append(rows[last]['time']-rows[first]['time'])
        for i in range(100):
            assert receive(rows,0,i/20000)==receive(rows,1,i/20000)
    assert len(widths)==9 and min(widths)>.0186
    print(f'27 внешних режимов, 9 пар, 18 контролей. Минимум интервала чтения {min(widths):.8f}.')


if __name__=='__main__':
    check()
