"""Regression, independent reference clocks and convergence checks for the coupled evolution."""
from pathlib import Path
import sys
import math
import csv
import subprocess
import os
import tempfile

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'analysis'))
import sky


def table(name):
    with (ROOT/'data'/('sky-'+name+'.csv')).open() as f:
        return [{k:v if k=='case' else float(v) for k,v in r.items()} for r in csv.DictReader(f)]


def selected(**keys):
    return [p for p in runs if all(p[k]==v for k,v in keys.items())]


def check_data():
    assert len(runs)==66
    expected={(case,n,e,b,k,word,j) for case,n,e,b,k,word in sky.experiments() for j in range(k)}
    assert expected=={tuple(r[k] for k in ('case','n','epsilon','background','bits','word','slot')) for r in runs}
    for p in runs:
        initial,center=sky.MODELS[p['case']]
        u=center+(p['slot']-(p['bits']-1)/2)*.05
        t=initial+u
        # Independent identity for the integral of sec(t).
        clock=math.log((1+math.sin(t))*math.cos(initial)/(math.cos(t)*(1+math.sin(initial))))
        assert abs(clock-p['tau'])<1e-10
        sign=1-2*p['bit']
        assert abs(p['reference']-sign*p['epsilon']*math.sin(u)*math.cos(t)/math.cos(initial)**2)<1e-11
        assert p['at_start']>p['minimum']<p['at_end']
        if not p['epsilon']:
            assert abs(p['eta']-t)<1e-9 and abs(p['minimum']-1)<1e-9 and p['phi']==0
        else:
            assert sign*p['phi']>.34*p['epsilon']
    for case in ('A','B'):
        for bit in (0,1):
            g=sorted(selected(case=case,bits=1,background=.6,bit=bit),key=lambda x:x['n'])
            assert len(g)==4
            for key in ['angular','mixed','pole']:
                assert g[-1][key]<g[0][key]/30
            assert abs(g[-1]['response']-g[-2]['response'])<.00005
            trace=[p for p in history if p['case']==case and p['bit']==bit]
            assert all(a['tau']<b['tau'] for a,b in zip(trace,trace[1:]))
            assert all(p['phi']==0 for p in trace if p['eta']<=0)
            assert abs(sky.point(trace,g[-1]['tau'],'phi')-g[-1]['phi'])<1e-9
        x,y=selected(case=case,n=2560,background=0,bits=1,epsilon=.08)
        assert x['initial_mass']==y['initial_mass'] and abs(x['phi']+y['phi'])<1e-11
        # Three doublings of epsilon in the same discretization.
        a=sorted(selected(case=case,n=2560,background=0,bits=1,bit=0),key=lambda x:x['epsilon'])
        diff=[b['response']-c['response'] for b,c in zip(a[1:],a)]
        assert all(3.9<x/y<4.1 for x,y in zip(diff[1:],diff))
        frame=[p for p in packet if p['case']==case and p['step']==0]
        assert len(frame)==81 and frame[-1]['expansion_out']<0 and frame[-1]['expansion_in']<0
        for p in frame:
            if abs(p['chi']-sky.MODELS[case][1])<.08:
                assert p['expansion_in']<0<p['expansion_out']
    for word in range(8):
        samples=selected(bits=3,n=5120,word=word)
        assert len(samples)==3
        assert int(''.join('1' if p['phi']<0 else '0' for p in samples),2)==word
        assert all(p['response']>.36 for p in samples)
        trace=[p for p in archive if p['word']==word]
        for p in samples:
            assert abs(sky.point(trace,p['tau'],'phi')-p['phi'])<1e-8
    for word in [2,5]:
        for slot in range(3):
            c,m,f=sorted(selected(bits=3,word=word,slot=slot),key=lambda x:x['n'])
            assert abs(f['response']-m['response'])<.001
            assert abs(m['response']-c['response'])>5*abs(f['response']-m['response'])
            assert f['mixed']<m['mixed']<c['mixed']


def repeat():
    with tempfile.TemporaryDirectory(prefix='sky-control-') as d:
        exe=Path(d)/'control'
        subprocess.run([os.getenv('CXX','c++'),'-std=c++17','-O2','-Wall','-Wextra',
                        str(ROOT/'analysis/sky.cpp'),'-o',str(exe)],check=True)
        ts,_=sky.execute(exe,'B',1280,.08,.6,1,1)
        p=sky.summarize('B',1280,.08,.6,1,1,ts)[0]
        original,=selected(case='B',n=1280,bits=1,bit=1,epsilon=.08)
        for key in ('response','phi','initial_mass','eta','minimum','angular','mixed'):
            assert abs(p[key]-original[key])<1e-9


if __name__=='__main__':
    runs,history,packet,archive=map(table,('runs','history','packet','archive'))
    check_data()
    repeat()
    print('42 nonlinear runs, 66 clock readings, 8 three-bit words, two controls and a repeat run passed.')
