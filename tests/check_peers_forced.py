"""Offline DR11 verification. Optional FITS cross-check takes the cache path."""
from collections import defaultdict
import csv
from decimal import Decimal as D, getcontext
from hashlib import sha256
from math import isclose,sin,cos,radians,sqrt,asin,degrees
from pathlib import Path
from statistics import median
import sys

DATA=Path(__file__).resolve().parents[1]/'data'
getcontext().prec=36
T='1716222'
C=D(58847)
K=D('0.003631')


def read(name):
    with (DATA/(name+'.csv')).open() as f:
        return list(csv.DictReader(f))


def close(a,b):
    assert isclose(float(a),float(b),rel_tol=2e-12,abs_tol=2e-13),(a,b)


def angle(r,o):
    a,b,x,y=[radians(float(v)) for v in (r['ra'],r['dec'],o['ra'],o['dec'])]
    return 7200*degrees(asin(sqrt(sin((b-y)/2)**2+cos(b)*cos(y)*sin((a-x)/2)**2)))


def verify_fits(cache,src,points,extra):
    from astropy.io import fits
    for i,components in src.items():
        path=cache/(i+'.fits')
        assert sha256(path.read_bytes()).hexdigest()==components['0']['sha256']
        fitsdata=fits.getdata(path)
        main=components['0']
        actual={str(r['ls_id_dr11']):r for r in fitsdata if r['brick_primary']
                and r['type']!='DUP' and angle(r,main)<=6.}
        assert set(actual)=={r['ls_id'] for r in components.values()}
        for k,source in components.items():
            r=actual[source['ls_id']]
            for name in ('ra','dec'):
                close(r[name],source[name])
            indices={int(e):j for j,e in enumerate(r['lc_epoch_index_w1'])
                     if e>=0 and min(r['lc_nobs_w1'][j],r['lc_nobs_w2'][j])>0}
            assert set(indices)=={int(e) for u,e in points if u==i}
            for e,j in indices.items():
                for b in ('W1','W2'):
                    value=float(r['lc_flux_'+b.lower()][j])
                    assert value==float(points[i,str(e)][b]['raw'] if k=='0' else extra[i,str(e),b][k])
                    if k=='0':
                        t=points[i,str(e)][b]
                        for srcname,col in [('flux_ivar','ivar'),('mjd','mjd'),('nobs','n'),
                                             ('fracflux','fracflux'),('rchisq','rchisq')]:
                            assert float(r['lc_'+srcname+'_'+b.lower()][j])==float(t[col])


def test(cache=None):
    ids=[r['id'] for r in read('echo-peers') if r['group']!='six']
    assert len(ids)==41 and ids[0]==T
    src=defaultdict(dict)
    for r in read('peers-forced-sources'):
        src[r['id']][r['k']]=r
    assert set(ids)==set(src)
    for i,c in src.items():
        main=c['0']
        assert set(c)==set(map(str,range(len(c)))) and len(main['sha256'])==64
        xy={'ra':main['ra0'],'dec':main['dec0']}
        assert angle(main,xy)<.126 and sum(angle(r,xy)<.3 for r in c.values())==1
        for s in c.values():
            assert abs(angle(main,s)-float(s['d']))<.00001
            assert angle(main,s)<=6
    extra=defaultdict(dict)
    for r in read('peers-forced-near'):
        extra[r['id'],r['epoch'],r['band']][r['k']]=D(r['raw'])
    assert sum(map(len,extra.values()))==3072
    points=defaultdict(dict)
    for r in read('peers-forced'):
        i,e,b=r['id'],r['epoch'],r['band']
        assert b not in points[i,e] and int(r['n'])>0 and D(r['ivar'])>0
        assert set(extra[i,e,b])==set(src[i])-{'0'}
        assert int(r['season'])==int(e)%2
        close(r['flux'],D(r['raw'])*K)
        close(r['err'],K/D(r['ivar']).sqrt())
        close(r['group_flux'],(D(r['raw'])+sum(extra[i,e,b].values()))*K)
        points[i,e][b]=r
    assert len(points)==983
    if cache:
        verify_fits(cache,src,points,extra)
    chosen={}
    used=defaultdict(list)
    for key,pair in points.items():
        assert set(pair)=={'W1','W2'}
        dates=[D(r['mjd']) for r in pair.values()]
        assert max(dates)-min(dates)<4
        for r in pair.values():
            assert int(r['late'])==int(D(r['mjd'])>C)
            assert int(r['use'])==all(t>56000 and abs(t-C)>7 for t in dates)
        if pair['W1']['use']=='1':
            chosen[key]=pair
        for pad in (1,7,30):
            if all(t>56000 and abs(t-C)>pad for t in dates):
                used[key[0],pad].extend(pair.values())
    assert len(chosen)==880
    assert sum(D(v['flux'])<0 for pair in chosen.values() for v in pair.values())==12
    result=read('peers-forced-rise')
    assert [x['id'] for x in result]==ids
    for r in result:
        i=r['id']
        for late,col in (('0','early'),('1','late')):
            assert 2*int(r[col])==sum(x['late']==late for x in used[i,7])
        for mode,pad,key in [('',7,'flux'),('group_',7,'group_flux'),('season_',7,'flux'),
                             ('',1,'flux'),('',30,'flux')]:
            vals=defaultdict(lambda:[[],[]])
            for q in used[i,pad]:
                j=q['band'][-1]+(q['season'] if mode=='season_' else '')
                vals[j][int(q['late'])].append(D(q[key]))
            ratios={j:[v/median(a)-1 for v in b] for j,(a,b) in vals.items()}
            floor=min(map(min,ratios.values()))
            suffix='' if pad==7 else str(pad)
            close(r[mode+'gain'+suffix],min(map(median,ratios.values())))
            assert int(r[mode+'above'+suffix])==int(floor>0)
            if pad==7:
                close(r[mode+'floor'],floor)
                for j,vector in ratios.items():
                    close(r[(mode[:-1] or 'rise')+j],median(vector))
    for mode,n,count in [('',9,1),('season_',3,2),('group_',2,1)]:
        u=mode+'gain'
        assert sum(D(t[u])>=D(result[0][u]) for t in result[1:])==n
        assert sum(int(t[mode+'above']) for t in result[1:])==count
    assert [t['id'] for t in result if t['above']=='1']==[T,'25819']
    from fractions import Fraction as F
    robust=read('peers-forced-tolerance')
    assert {(u['id'],u['split']) for u in robust}=={
        (v['id'],str(s)) for v in result for s in (0,1)
        if int(v['season_above' if s else 'above'])}
    for u in robust:
        cells=defaultdict(lambda:[[],[]])
        for q in used[u['id'],7]:
            j=q['band']+(q['season'] if u['split']=='1' else '')
            cells[j][int(q['late'])].append((F(q['flux']),F(q['err'])))
        def delta(z):
            d=[]
            for a,b in cells.values():
                a=sorted(v+z*e for v,e in a)
                ref=(a[len(a)//2]+a[(len(a)-1)//2])/2
                d.extend(v-z*e-ref for v,e in b)
            return min(d)
        lo,hi=F(u['low']),F(u['high'])
        assert hi-lo==F(1,10**8) and delta(lo)>0>=delta(hi)
        assert delta(1)==F(u['gap1']) and delta(2)==F(u['gap2'])
    visits={(r['id'],r['epoch']):r for r in read('echo-peers-visits')}
    ab={(r['id'],r['epoch'],r['band']):r for r in read('echo-peers-epochs')}
    matched=read('peers-forced-match')
    assert {(r['id'],r['epoch']) for r in matched}==set(chosen)
    assert len(matched)==len({(r['id'],r['epoch_l1b']) for r in matched})==880
    assert sum(int(u['kept']) for u in matched)==676
    cells=defaultdict(lambda:[[],[]])
    for r in matched:
        i=r['id']
        v=visits[i,r['epoch_l1b']]
        assert v['valid']==r['kept'] and v['cross']=='0' and v['late']==r['late']
        for b,q in chosen[i,r['epoch']].items():
            assert D(q['mjd'])>D(v['start'])-10 and D(q['mjd'])<D(v['end'])+10
            assert q['late']==r['late'] and q['season']==r['season']
            close(q['flux'],r['f'+b[-1]])
            if r['kept']=='1':
                close(ab[i,r['epoch_l1b'],b]['flux'],r['l1b'+b[-1]])
        if i!=T:
            cells[i,r['season'],r['late']][int(r['kept'])].append(r)
    seen=defaultdict(list)
    summary=read('peers-forced-selection')
    assert len(summary)==sum(bool(a and b) for a,b in cells.values())==73
    for row in summary:
        i=row['id']
        a,b=cells.pop((i,row['season'],row['late']))
        assert (len(a),len(b))==(int(row['n_failed']),int(row['n_kept']))
        for band in ('1','2'):
            val=median(D(q['f'+band]) for q in a)/median(D(q['f'+band]) for q in b)
            close(row['ratio'+band],val)
            seen[band,i].append(val)
    for b,n,x in [('1',23,.9250113173631613),('2',25,.8059580170270904)]:
        z=[median(vals) for (j,i),vals in seen.items() if j==b]
        assert len(z)==32 and sum(t<1 for t in z)==n
        close(median(z),x)
    print('OK: DR11, 41 targets, 880 epochs, 204 excluded by AB, 73 matched strata.',
          'FITS verified.' if cache else 'Offline.')


if __name__=='__main__':
    test(Path(sys.argv[1]) if len(sys.argv)>1 else None)
