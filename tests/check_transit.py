"""Check the full two-sign series, receiver and independent surface calibration."""
import csv
import math
import sys
from itertools import groupby
from pathlib import Path
from bisect import bisect_left

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'analysis'))
from transit import CASES, DATA, N, surface


def table(file):
    with (DATA/(file+'.csv')).open(encoding='utf8') as f:
        for row in csv.DictReader(f):
            yield {k:v if k in ('control','profile') else float(v) for k,v in row.items()}


def key(r):
    return r['duration'],r['dose']


def receive(rows,bit,offset):
    times=[r['time'] for r in rows]
    # Each noise realization can issue an earlier correct decision.
    # Check the worst case before the first guaranteed threshold crossing.
    for j in range(math.floor((times[-1]-offset)/.005)+1):
        t=j*.005+offset
        i=max(1,bisect_left(times,t))
        u=(t-times[i-1])/(times[i]-times[i-1])
        label='Y'+str(bit)
        signed=(2*bit-1)*((1-u)*rows[i-1][label]+u*rows[i][label])
        if signed-.4>.5:
            return t
        assert signed-.4>-.5
    raise AssertionError("No detection")


def checks():
    reports={key(s):s for s in table('transit')}
    ref={key(r):r for r in table('parent-flux')}
    assert list(reports)==CASES
    for dt in (.04,.06,.08):
        cut=ref[dt,0]['critical']
        assert surface(dt,cut-5e-6,1024,False)[2]>0>surface(dt,cut+5e-6,1024,False)[2]
        assert abs(surface(dt,.1)[-1]-ref[dt,.1]['v_end'])<4e-8
    for pair,r in reports.items():
        assert r['N']==N and r['source_untrapped']>.05
        assert r['min_F4']>.47 and r['minG']>.8 and r['minL']>.8 and r['minB']>.99
        assert abs(r['incoming']+1)<1e-5 and abs(r['outgoing']-1)<1e-5
        assert abs(r['bounce_rate']-2500)<1 and abs(r['precursor'])<3e-9
        assert r['b_end']>0 and abs(r['b_end']-ref[pair]['b_end'])<1e-9
        assert r['cR']<2e-6 and r['ch']<1.3e-4 and r['cK']<4e-4 and r['cf']<.08
    seen=set()
    for pair,it in groupby(table('transit-wave'),key):
        seen.add(pair)
        rows=list(it)
        assert all(r['Y1']==-r['Y0'] for r in rows)
        assert rows[0]['time']==0
        assert all(0<b['time']-a['time']<.001 for a,b in zip(rows,rows[1:]))
        assert reports[pair]['peak']==max(r['Y1'] for r in rows)
        assert min(r['Y1'] for r in rows)>-.006
        for offset in (i*5e-5 for i in range(100)):
            assert receive(rows,1,offset)==receive(rows,0,offset)
    assert seen==set(CASES)
    for pair,it in groupby(table('transit-map'),key):
        rows=list(it)
        assert len(rows)==1025
        assert rows[440]['eta']==0 and rows[440]['central']==reports[pair]['bounce_rate']
        for r in rows:
            start,code=r['profile'].split(':')
            assert int(start)+len(bytes.fromhex(code))<=401
        assert rows[40]['eta']==-1 and rows[40]['Y']==0
    more=list(table('transit-checks'))
    for r in more:
        main=reports[key(r)]
        if r['control']=='mesh':
            if r['N']==1600:
                assert abs(r['peak']-main['peak'])<5e-5
                assert r['cf']<.04 and abs(r['bounce_rate']-2500)<.1
        elif r['control']=='blank':
            assert r['peak']==r['incoming']==r['bounce_rate']==0
        else:
            assert abs(r['peak']-main['peak'])<2e-7
    print('Геометрия, источник, сходимость, оба знака и 100 фаз выборки для 11 режимов проверены.')


if __name__=='__main__':
    checks()
