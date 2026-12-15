"""Rebuild the IR samples by independent ID, quality and calibration checks."""
from collections import defaultdict
from csv import DictReader
from pathlib import Path
from statistics import median
from math import log10,sqrt,isclose

DATA=Path(__file__).resolve().parents[1]/'data'


def table(s):
    with (DATA/(s+'.csv')).open() as f:
        return list(DictReader(f))


def main():
    d=table('peers-signed-dn')
    m=table('peers-signed-meta')
    frame=table('echo-peers-frames')
    src={(x['id'],x['source_id']):x for x in d}
    z={(x['id'],x['scan_id'],x['frame_num'],x['band']):x for x in m}
    w=[{k[:-1] for k in z if k[-1]==b} for b in '12']
    assert len(w[0]&w[1])==13452
    assert len(d)==len(frame)==len(src)==12255 and len(z)==len(m)==26993
    assert set(src)=={(r['id'],r['source_id']) for r in frame}
    kept=negative=limits=0
    bins=defaultdict(list)
    discrepancies=[]
    for r in frame:
        dn=src[r['id'],r['source_id']]
        point=[float(r['mjd'])]
        for j,b in enumerate('12'):
            cal=z[r['id'],r['scan_id'],r['frame_num'],b]
            assert abs(float(cal['mjd_obs'])-point[0])<1e-4
            if 'null' in [dn['w'+b+'flux'],dn['w'+b+'sigflux'],cal['magzp']]:
                continue
            y=float(dn['w'+b+'flux'])
            e=float(dn['w'+b+'sigflux'])
            if e<=0:
                continue
            zp=float(cal['magzp'])
            if r['ph_qual'][j] in 'ABC':
                discrepancies.append(abs(float(r['w'+b+'mpro'])+2.5*log10(y)-zp))
            unit=3631000/(10**(.4*zp)*10**(.4*(2.699,3.339)[j]))
            point.extend([unit*y,unit*e])
        if len(point)!=5 or r['cc_flags']!='0000' or r['moon_masked']!='00':
            continue
        if not (r['nb']=='1' and r['na']=='0' and float(r['saa_sep'])>5 and
                float(r['qual_frame'])*float(r['qi_fact'])>0):
            continue
        kept+=1
        negative+=sum(y<0 for y in point[1::2])
        limits+=r['ph_qual'].count('U')
        if r['cross']=='0':
            bins[r['id'],r['epoch']].append(point)
    assert max(discrepancies)<.0007
    assert (kept,negative)==(10769,50)
    print('Magnitude checks',len(discrepancies),'worst',max(discrepancies),'U',limits)
    visits=table('peers-signed-visits')
    assert len(visits)==len([g for g in bins.values() if len(g)>=5])==972
    assert sum(int(r['n']) for r in visits)==10701
    seen=set()
    for r in visits:
        key=r['id'],r['epoch']
        assert key not in seen
        seen.add(key)
        pts=bins[key]
        assert len(pts)==int(r['n'])>=5
        assert all((v[0]>58847)==bool(int(r['late'])) for v in pts)
        ns=len(pts)
        for offset,k in ((1,'1'),(3,'2')):
            mean=sum(x[offset] for x in pts)/ns
            var=max(sum(x[offset+1]**2 for x in pts)/ns**2,
                    sum((x[offset]-mean)**2 for x in pts)/(ns*(ns-1)))
            assert isclose(mean,float(r['w'+k]),rel_tol=1e-11)
            assert isclose(sqrt(var),float(r['e'+k]),rel_tol=1e-11)
    rows=table('peers-signed-rise')
    assert len(rows)==92
    for s in rows:
        t=[u for u in visits if u['id']==s['id'] and (s['kind']=='all' or u['ab']=='1')]
        early=[u for u in t if u['late']=='0']
        late=[u for u in t if u['late']=='1']
        assert len(early)==int(s['early']) and len(late)==int(s['late'])
        if len(early)<8 or len(late)<5:
            assert s['gain']==''
            continue
        ratio=[[float(u[k])/median(float(v[k]) for v in early) for u in late] for k in ('w1','w2')]
        assert abs(min(map(median,ratio))-1-float(s['gain']))<1e-12
        assert bool(int(s['above']))==(min(map(min,ratio))>1)
    for kind,n,reach,above in [('all',40,3,3),('same',28,0,1)]:
        cut=float(next(r['gain'] for r in rows if r['sample']=='target' and r['kind']==kind))
        peer=[r for r in rows if r['kind']==kind and r['sample']=='peer' and r['gain']]
        assert (len(peer),sum(float(r['gain'])>=cut for r in peer),sum(int(r['above']) for r in peer))==(n,reach,above)
    print('All 972 visits and 92 matched rows verified')


if __name__=='__main__':
    main()
