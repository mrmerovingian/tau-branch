"""Regression, convergence, sign blindness and a fresh run of the coupled code."""
import csv
import math
import sys
import subprocess
import tempfile
import os
from pathlib import Path

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'analysis'))
from central import cases, path, read, accumulate, summarize


def table(name):
    with (ROOT/'data'/(name+'.csv')).open() as src:
        return [{k:v if k=='case' else float(v) for k,v in row.items()} for row in csv.DictReader(src)]


def check():
    data=table('central')
    assert len(data)==len(list(cases()))==26
    index={(r['case'],r['N']):r for r in data}
    def row(name,n=1600):
        return index[name,n]
    for r in data:
        assert r['min_L']>0 and r['min_B']>0 and r['min_G']>0
        assert r['eta_cut_ray']<r['eta_root_ray']<r['t_edge']<r['t_exit']<r['t_last']
        assert r['margin77']>0 and r['b_cut']>0
        if r['sign']:
            assert .95<r['sign']*r['out_score']<1.01 and abs(r['residual'])<4e-6
        else:
            assert r['out_score']==r['scalar_total']==r['peak']==0
    bg=row('background')
    for key,target in [('t_bounce',0),('t_center',0),('t_exit',1),('t_edge',.96),('t_last',1.04),
                       ('eta_root_ray',.801034719),('m_cut',2.13/2),('center_A',1)]:
        assert abs(bg[key]-target)<2e-9
    m=row('main')
    for key in ['m_end','dust_total','scalar_total','eta_root_ray','min_B','t_bounce']:
        assert m[key]==row('negative')[key]
    assert m['out_score']==-row('negative')['out_score']
    assert m['dust_total']>1e-3 and m['scalar_total']>0 and m['matter_total']<0
    assert row('common')['y_surface']<0 and row('common_neg')['y_surface']<0
    assert row('zero_dose')['dust_total']==row('passive')['scalar_total']==0
    assert row('passive')['t_bounce']<m['t_bounce']<row('strong')['t_bounce']
    for name in ('late','early','null','wide','wide_mask','slow','common'):
        assert abs(row(name)['out_score']-m['out_score'])<4e-6
    for name in ('main','strong'):
        at=[row(name,n) for n in (400,800,1600,2400)]
        errors=[abs(a['out_score']-b['out_score']) for a,b in zip(at,at[1:])]
        assert errors[0]>errors[1]>errors[2] and errors[2]<2e-5
        for key in ('mass_err','mass_err2','max_cf','max_cK'):
            assert at[-1][key]<at[-2][key]<at[0][key],key
    assert row('null')['mass_err']<.26*row('null_coarse',800)['mass_err']
    tracks=table('central-path')
    waves=table('central-wave')
    assert len(tracks)==2010 and len(waves)==1930
    for w in waves:
        assert abs(w['total']-w['tag']-w['other'])<2e-11
    for name in set(w['case'] for w in waves):
        pts=[r for r in tracks if r['case']==name]
        assert len(pts)==201 and pts[0]['eta']==0 and pts[-1]['eta']==1
        assert all(r['p']>0 and r['flux']>=0 for r in pts)
        assert all(b['a_mid']>a['a_mid'] and b['dust']>=a['dust'] and b['field']>=a['field']
                   for a,b in zip(pts,pts[1:]))
    with tempfile.TemporaryDirectory() as d:
        tmp=Path(d)
        exe=tmp/'test'
        subprocess.run([os.environ.get('CXX','c++'),'-std=c++17','-O2',
                        ROOT/'analysis/central.cpp','-o',exe],check=True)
        c=next(cases())
        with path(tmp,c).open('w') as f:
            subprocess.run([exe,*map(str,list(c.values())[1:])],check=True,stdout=f)
        series=read(tmp,c)
        accumulate(series,c)
        fresh=summarize(c,series)
        for key in ('t_exit','mass_err2','scalar_total','dust_total','out_score','tag_score'):
            assert math.isclose(fresh[key],row('main',400)[key],rel_tol=1e-6,abs_tol=2e-10)
    print('OK — 26 runs, geometry, sign, convergence, surface and flux, fresh C++ calculation')


if __name__=='__main__':
    check()
