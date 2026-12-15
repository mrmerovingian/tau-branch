"""Independent catalogue, exposure, rank and interval checks for the Mandal sample."""
from collections import defaultdict
from csv import DictReader
from decimal import Decimal as D
from hashlib import sha256
from itertools import combinations,product
from math import isclose,sqrt
from pathlib import Path
from statistics import median,quantiles
from tarfile import open as tar_open
import sys

BASE = Path(__file__).resolve().parents[1]/'data'
RAW_HASH = {'':'e88f3bdc941151355a4509fc003362a03d188f67a580e32d86904b067876363d',
            '-lag':'14ce20d86757f508febf9f609b970df3c1d5e9d8eaf6d4b0de07e7737346627c',
            '-windows':'64179bb91ed23d4d66707b65771f6492b1a0056f1daabce7ca8f7e6763eaa5aa'}
METHODS = ('adc','jav','raw')


def data(suffix):
    p = BASE/('echo-sample'+suffix+'.csv')
    if suffix in RAW_HASH:
        assert sha256(p.read_bytes().replace(b'\r\n',b'\n')).hexdigest()==RAW_HASH[suffix]
    with p.open(encoding='utf-8') as f:
        return list(DictReader(f))


def near(x,y):
    assert isclose(float(x),float(y),abs_tol=1e-12,rel_tol=1e-12), (x,y)


def belongs(r,group):
    return (group=='all' or group=='sample'+r['sample'] or
            (group=='analog' and D(r['z'])<=D('.33') and D('44.30')<=D(r['logL'])<=D('45.20')))


def check_lags(info,lags):
    assert len(info)==478 and len(lags)==862
    assert sum(int(r['nopt']) for r in info.values())==99343
    assert sum(int(r['n1'])+int(r['n2']) for r in info.values())==14472
    assert sum(r['sample']=='1' for r in info.values())==83
    assert all(belongs(r,'analog')==bool(int(r['alias'])) for r in info.values())
    assert sum(belongs(r,'analog') for r in info.values())==42
    assert sum(D(r['z'])>2 for r in info.values())==3
    for band,n,m,cnt in [('W1',446,446,412),('W2',416,400,364)]:
        r = [x for (k,b),x in lags.items() if b==band]
        assert (len(r),sum(bool(x['adc']) for x in r),sum(bool(x['jav']) for x in r))==(n,m,m)
        assert sum(int(x['adc'])>int(x['raw']) for x in r if x['adc'])==cnt
    both = [k for k in info if all((k,b) in lags for b in ('W1','W2'))]
    pairs = [k for k in both if all(lags[k,b][m] for b in ('W1','W2') for m in METHODS)]
    assert (len(both),len(pairs))==(384,373)

    def contrast(k,m):
        x,y = lags[k,'W1'],lags[k,'W2']
        d = int(y[m])-int(x[m])
        return (d-int(y[m+'_minus'])-int(x[m+'_plus']),d,d+int(y[m+'_plus'])+int(x[m+'_minus']))

    for s,j,expected in [(1,1,237),(-1,1,37),(1,0,12),(-1,2,0)]:
        assert sum(all(s*contrast(k,m)[j]>0 for m in METHODS) for k in pairs)==expected
    orders = data('-order')
    assert len(orders)==12
    for row in orders:
        ids = [k for k in pairs if belongs(info[k],row['group'])]
        m = row['method']
        lo,d,hi = zip(*(contrast(k,m) for k in ids))
        stats = (len(ids),sum(x>0 for x in d),d.count(0),sum(x<0 for x in d),
                 sum(x>0 for x in lo),sum(x<0 for x in hi))
        assert tuple(int(row[field]) for field in 'n pos tie neg strict_pos strict_neg'.split())==stats
        x,y = ([int(lags[k,b][m]) for k in ids] for b in ('W1','W2'))
        near(median(x),row['med1'])
        near(median(y),row['med2'])
        q = quantiles([j/i for i,j in zip(x,y)],n=10,method='inclusive')
        for t in (1,5,9):
            near(q[t-1],row['q'+str(10*t)])


def rank2(xs):
    return [sum((i>j)-(i<j) for j in xs) for i in xs]


def rho(x,y):
    a,b = rank2(x),rank2(y)
    return sum(i*j for i,j in zip(a,b))/sqrt(sum(i*i for i in a)*sum(j*j for j in b))


def scores(block):
    x,b,a = ([D(r[k]) for r in block] for k in ('ir','b','a'))
    low,high = [0]*3,[0]*3
    for p,q in combinations(block,2):
        for k in (0,1,2):
            def side(r,key):
                if key=='ir':
                    return [D(r['ir'])+s*k*D(r['err']) for s in (-1,1)]
                if k==0:
                    return [D(r[key])]
                return [D(r[key+str(k)+tag]) for tag in ('lo','hi')]
            def possible(key):
                return {(i>j)-(i<j) for i in side(p,key) for j in side(q,key)}
            vals = [u*(v-w) for u,v,w in product(*(possible(key) for key in ('ir','b','a')))]
            low[k] += min(vals)
            high[k] += max(vals)
    assert low[2]<=low[1]<=low[0]==high[0]<=high[1]<=high[2]
    return len(x),rho(x,b),rho(x,a),low[0],low[1],high[1],low[2],high[2]


def key(r):
    return tuple(r[k] for k in ('id','band','lag','width'))


def check_direction(info,windows):
    by = defaultdict(list)
    for row in windows:
        assert int(row['nb'])>0 and int(row['na'])>0
        by[key(row)].append(row)
    assert len(by)==1080 and len(windows)==13219
    rows = data('-direction')
    assert len(rows)==len(by) and set(map(key,rows))==set(by)
    calculated = {}
    for r in rows:
        block = by[key(r)]
        assert len(set(w['mjd'] for w in block))==len(block)>=6
        result = scores(block)
        for x,field in zip(result,'n before after diff lo1 hi1 lo2 hi2'.split()):
            near(x,r[field])
        calculated[key(r)] = result
    summary = data('-scan')
    assert len(summary)==64
    for r in summary:
        group = r['group']
        sel = [t for (i,b,l,w),t in calculated.items() if (b,l,w)==(r['band'],r['lag'],r['width'])
               and belongs(info[i],group)]
        assert len(sel)==int(r['n'])
        if not sel:
            assert r['before']==r['after']==''
            continue
        _,a,b,d,m,p,u,v = zip(*sel)
        near(median(a),r['before'])
        near(median(b),r['after'])
        counts = [sum(x>y for x,y in zip(a,b)),sum(x>0 for x in d),d.count(0),
                  sum(x>0 for x in m),sum(x<0 for x in p),sum(x>0 for x in u),sum(x<0 for x in v)]
        assert counts==[int(r[k]) for k in 'rho_pos pos tie pos1 neg1 pos2 neg2'.split()]
    for band,expected in [('W1',{'2563437','2582316','2608700'}),('W2',{'2563437','2582316'})]:
        test = {i for (i,b,l,w),v in calculated.items() if (b,l,w)==(band,'180','30') and v[4]>0}
        assert test==expected


def originals(path,info,lags,windows):
    # Optional: re-read the exact authors' tables. No dependence on extraction code.
    lc = path/'apjad414dt3_mrt.tar.gz'
    lagfile = path/'apjad414dt4_mrt.txt'
    assert sha256(lc.read_bytes()).hexdigest()=='199506e5a9016d76112ac98b71950701e52833427f5d0812828e38cd15cc75f1'
    assert sha256(lagfile.read_bytes()).hexdigest()=='fabf027793f2acb9eb22bfd4a3aee2a46c6709863d42f2a7c9f138081ad446a3'
    tab = lagfile.read_text('ascii').splitlines()[40:]
    assert len(tab)==len(info)
    for row in tab:
        vals = row.split()
        k = vals[0]
        assert vals[:5]==[info[k][h] for h in ('id','sdss','z','logL','errL')]
        for b,s in [('W1',row[56:110]),('W2',row[110:])]:
            if (k,b) not in lags:
                assert not s.strip()
            else:
                v = lags[k,b]
                assert s.split()==[v[j] for j in ('rmax p raw raw_minus raw_plus adc adc_minus adc_plus '
                                                   'jav jav_minus jav_plus').split() if v[j]]
    optic,ir,adc = defaultdict(list),defaultdict(list),defaultdict(list)
    with tar_open(lc,'r:gz') as f:
        for file in f.getnames()[:3]:
            for raw in f.extractfile(file).read().decode('ascii').splitlines():
                k = raw[:7].strip()
                if k not in info:
                    continue
                tup = D(raw[8:20]),D(raw[21:28]),D(raw[29:35])
                if '3a' in file:
                    optic[k].append(tup)
                else:
                    (ir if '3b' in file else adc)[k,raw[36:38]].append(tup)
    indexed = {(*key(q),D(q['mjd'])):q for q in windows}
    assert len(indexed)==len(windows)
    for i,r in info.items():
        assert int(r['nopt'])==len(optic[i])
        ts,flux,_ = zip(*optic[i])
        near(min(ts),r['mjd0'])
        near(max(ts),r['mjd1'])
        near(median(flux),r['opt'])
        dec = quantiles(flux,n=10,method='inclusive')
        near(dec[0],r['p10'])
        near(dec[-1],r['p90'])
        for b in ('W1','W2'):
            visits = ir[i,b]
            assert len(visits)==len(adc[i,b])==int(r['n'+b[-1]])
            if (i,b) in lags:
                d = median(1-y/x for (_,x,_),(_,y,_) in zip(visits,adc[i,b]))
                assert abs(d-D(lags[i,b]['disk']))<=D('.00000000501')
            nearby = {t:[(x-t,y,e) for x,y,e in optic[i] if abs(x-t)<=425] for t,_,_ in visits}
            for shift,w in product((90,180,270,365),(30,60)):
                usable = []
                for t,y,e in visits:
                    z = [[(mag,err) for dt,mag,err in nearby[t] if abs(dt-j)<=w] for j in (-shift,shift)]
                    if all(z):
                        usable.append((t,y,e,z))
                if len(usable)<6:
                    continue
                for t,y,e,z in usable:
                    row = indexed.pop((i,b,str(shift),str(w),t))
                    assert y==D(row['ir']) and e==D(row['err'])
                    for letter,measurements in zip('ba',z):
                        assert len(measurements)==int(row['n'+letter])
                        for h,tag in enumerate(('2lo','1lo','','1hi','2hi'),-2):
                            assert median(x+h*err for x,err in measurements)==D(row[letter+tag])
    assert not indexed
    print('Original optical and WISE tables agree')


if __name__=='__main__':
    info = {r['id']:r for r in data('')}
    lags = {(r['id'],r['band']):r for r in data('-lag')}
    windows = data('-windows')
    check_lags(info,lags)
    check_direction(info,windows)
    if len(sys.argv)==2:
        originals(Path(sys.argv[1]),info,lags,windows)
    print('478 AGNs, 862 lag rows, 1080 direction tests and 64 summaries OK')
