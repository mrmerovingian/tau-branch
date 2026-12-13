"""Validate the saved sweep, timing criterion, convergence and independent holdout runs."""
import csv
import sys
import os
import subprocess
import tempfile
from itertools import groupby
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'analysis'))
from coupled import DATA, value, pair, TIMES, FLOWS, DURATIONS, write


def table(name):
    with (DATA/name).open(encoding='utf-8') as f:
        return [{k:float(v) for k,v in r.items()} for r in csv.DictReader(f)]


def check_rows():
    results = table('coupled.csv')
    grouping = lambda r:(r['duration'], r['dose'])
    traces = {key:list(rows) for key,rows in groupby(table('coupled-wave.csv'),grouping)}
    assert len(results)==len(traces)==len(FLOWS)*len(DURATIONS)==68
    for s in results:
        pulse = traces[grouping(s)]
        assert len(pulse)==129 and pulse[64]['U']==0 and pulse[0]['time']==0
        assert all(p['Y1']==-p['Y0'] for p in pulse)
        assert all(a['time']<b['time'] for a,b in zip(pulse,pulse[1:]))
        for t,col in zip(TIMES,('Y_early','Y_late')):
            assert abs(value(pulse,t,'Y1')-s[col])<2e-11
        assert abs(pulse[64]['Y1']-s['Y_center'])<1e-11
        # Generalized Vaidya exterior in front of the scalar. At first contact
        # F_D=1-2M/r+κ/r⁴. M may change during the signal.
        assert abs(s['min_F4']-(1-s['mass_front']/2+2.13/256)) < 2e-8
        assert s['min_rV']>.52 and s['min_F4']>.41
        assert s['max_CV']<1.5e-4 and s['max_CU']<8e-7
        if s['dose']==0:
            assert abs(s['mass_front']-1.065)<2e-10
            assert abs(s['Y_center']-.998429710)<1e-6
        else:
            assert s['mass_front']>1.065
    assert [(s['duration'],s['dose']) for s in results if s['Y_early']<=.4] == [
        (.08,1.06),(.08,1.07),(.08,1.08)]
    margins = [(i/10000, min(value(row,i/10000,'Y1') for row in traces.values()))
               for i in range(601)]
    window=[t for t,y in margins if y>.4]
    assert len(window)==round((max(window)-min(window))*1e4)+1
    assert min(r['Y_late'] for r in results)>.58
    print('Времена на сетке с шагом 0,0001',min(window),max(window))
    print('Наибольший минимум на сетке',max(margins,key=lambda item:item[1]))


def convergence():
    checks=table('coupled-checks.csv')
    for c in checks:
        assert abs(c['dr_mid_10x']/c['dr_mid']-100)<.06
        assert c['mass_drift_off']<2e-8
    for dose,dt in [(0,.08),(.5,.08),(1.08,.08),(1.08,.04)]:
        lo,mid,hi = [c for c in checks if (c['dose'],c['duration'],c['width'])==(dose,dt,.06)]
        for key in ('Y_center','Y_early','Y_late'):
            assert abs(hi[key]-mid[key])<2e-8<abs(mid[key]-lo[key])
        assert hi['max_CU']<1e-7 and hi['max_CV']<1e-5
    # Thin interface limit toward the analytic test-field result, zero incoming flux.
    controls=[c for c in checks if not c['dose'] and c['N']==128]
    assert abs(min(controls,key=lambda c:c['width'])['Y_center']-.998429710)<1e-7


def holdout():
    # Alternate duration and intermediate strengths, independent of the two displayed families.
    with tempfile.TemporaryDirectory(prefix='tau-holdout-') as tmp:
        exe=Path(tmp)/'solve'
        subprocess.run([os.environ.get('CXX','c++'),'-O3','-std=c++17',
                        ROOT/'analysis/coupled.cpp','-o',exe],check=True)
        with ThreadPoolExecutor(max_workers=4) as pool:
            cases=list(pool.map(lambda q:pair(exe,q,.06,160)[0],
                                [.03,.19,.39,.61,.83,.97,1.035,1.075]))
        assert all(r['Y_late']>.4 and r['min_F4']>0 for r in cases)
        print('Дополнительные случаи',len(cases),'минимум',min(r['Y_late'] for r in cases))
        write('coupled-holdout.csv',cases)


if __name__=='__main__':
    check_rows()
    convergence()
    holdout()
