"""Mandal et al. 2024, ApJ 968, 59: paired lags and time direction in real fluxes."""
from bisect import bisect_left, bisect_right
from collections import defaultdict
from csv import DictReader, DictWriter
from decimal import Decimal
from hashlib import sha256
from io import BytesIO
from itertools import combinations, product
from math import sqrt
from pathlib import Path
from statistics import median
from tarfile import open as tar_open
import sys

DATA = Path(__file__).resolve().parents[1]/'data'
BASE = 'https://content.cld.iop.org/journals/0004-637X/968/2/59/revision1/'
SOURCES = {'apjad414dt3_mrt.tar.gz':'199506e5a9016d76112ac98b71950701e52833427f5d0812828e38cd15cc75f1',
           'apjad414dt4_mrt.txt':'fabf027793f2acb9eb22bfd4a3aee2a46c6709863d42f2a7c9f138081ad446a3'}
BANDS = ('W1','W2')
LAGS,WIDTHS = (90,180,270,365),(30,60)
METHODS = ('raw','adc','jav')
US = 10**6  # units of 10^-6 day


def csvdata(suffix):
    with (DATA/('echo-sample'+suffix+'.csv')).open(encoding='utf-8') as f:
        return list(DictReader(f))


def write(suffix,rows):
    with (DATA/('echo-sample'+suffix+'.csv')).open('w',encoding='utf-8',newline='') as f:
        out = DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n')
        out.writeheader()
        out.writerows(rows)
    print(suffix or 'targets',len(rows))


def load(option):
    data = []
    for name,h in SOURCES.items():
        if option=='--fetch':
            from urllib.request import urlopen
            with urlopen(BASE+name,timeout=90) as fp:
                body = fp.read()
        else:
            body = Path(option,name).read_bytes()
        assert sha256(body).hexdigest()==h
        data.append(body)
    return data


def quantile(values,q):
    seq = sorted(values)
    a,b = divmod(q*(len(seq)-1),100)
    return seq[a] if not b else ((100-b)*seq[a]+b*seq[a+1])/100


def measure(t):
    return int(Decimal(t)*US)


def fl(v):
    return int(Decimal(v)*10000)


def parse(optdata,lagdata):
    opt,obs,adj = defaultdict(list),defaultdict(list),defaultdict(list)
    with tar_open(fileobj=BytesIO(optdata),mode='r:gz') as f:
        for letter,skip in (('a',16),('b',16),('c',17)):
            with f.extractfile('datafile3'+letter+'.txt') as file:
                rows = file.read().decode('ascii').splitlines()[skip:]
            for line in rows:
                key,time,v,err,survey = line.split()
                point = (measure(time),fl(v),fl(err))
                if letter=='a':
                    opt[key].append(point)
                else:
                    (obs if letter=='b' else adj)[key,survey[:2]].append(point)
    assert sum(map(len,opt.values()))==99343
    assert sum(map(len,obs.values()))==sum(map(len,adj.values()))==14472
    # Only descriptive matching: within 0.30 dex of either first-epoch Lbol.
    with (DATA/'echo-physics-lag.csv').open() as f:
        levels = {float(q['logL']) for q in DictReader(f) if q['epoch']=='1'}
    assert len(levels)==2
    sources,press = [],[]
    for r in lagdata.decode('ascii').splitlines()[40:]:
        key,sdss,z,l,err = (r[i:j].strip() for i,j in [(0,7),(8,27),(28,33),(34,39),(40,44)])
        points = sorted(opt[key])
        values = [x for t,x,e in points]
        near = float(z)<=.33 and min(abs(float(l)-t) for t in levels)<=.30
        sources.append(dict(id=key,sdss=sdss,sample=1 if key.startswith('OB') else 2,
                            z=z,logL=l,errL=err,alias=int(near),nopt=len(points),
                            opt=median(values)/1e4,p10=quantile(values,10)/1e4,
                            p90=quantile(values,90)/1e4,mjd0=points[0][0]/US,
                            mjd1=points[-1][0]/US,n1=len(obs[key,'W1']),n2=len(obs[key,'W2'])))
        for band,cols in zip(BANDS,[(57,62,70,75,80,84,89,93,98,103,107,111),
                                    (111,116,123,128,132,136,141,145,149,154,159,163)]):
            # Author table 4 uses fixed-width data with missing runs of fields.
            vals = [r[i-1:j-1].strip() for i,j in zip(cols,cols[1:])]
            if not vals[2]:
                assert not any(vals)
                continue
            w = obs[key,band]
            a = adj[key,band]
            assert len(w)==len(a) and all(abs(x[0]-y[0])<=1 for x,y in zip(w,a))
            fraction = median((x-y)/x for (_,x,_),(_,y,_) in zip(w,a))
            entry = dict(id=key,band=band,rmax=vals[0],p=vals[1])
            labels = [m+s for m in METHODS for s in ('','_minus','_plus')]
            entry.update(zip(labels,vals[2:]))
            press.append(dict(**entry,disk=round(fraction,8)))
    assert len(sources)==len(opt)==478 and len(press)==862
    write('',sources)
    write('-lag',press)
    windows = []
    for (ident,band),visits in obs.items():
        dates = sorted(opt[ident])
        times = [t for t,_,_ in dates]
        for lag,width in product(LAGS,WIDTHS):
            group = []
            for t,y,e in visits:
                row = dict(id=ident,band=band,lag=lag,width=width,mjd=t/US,ir=y/1e4,err=e/1e4)
                for side,dt in [('b',-lag),('a',lag)]:
                    i = bisect_left(times,t+(dt-width)*US)
                    j = bisect_right(times,t+(dt+width)*US)
                    if j==i:
                        break
                    row['n'+side] = j-i
                    for k,kname in [(0,''),(-1,'1lo'),(1,'1hi'),(-2,'2lo'),(2,'2hi')]:
                        row[side+kname] = median(v+k*u for _,v,u in dates[i:j])/1e4
                else:
                    group.append(row)
            if len(group)>=6:
                windows.extend(group)
    write('-windows',windows)


def groups(info):
    yield 'all'
    yield 'sample'+str(info['sample'])
    if int(info['alias']):
        yield 'analog'


def ordering(objects):
    by_id = defaultdict(dict)
    for row in csvdata('-lag'):
        by_id[row['id']][row['band']] = row
    rows = []
    for group in ('all','sample1','sample2','analog'):
        pairs = [(p['W1'],p['W2']) for key,p in by_id.items() if len(p)==2
                 and p['W2']['adc'] and group in groups(objects[key])]
        for method in METHODS:
            x,y = zip(*[(int(a[method]),int(b[method])) for a,b in pairs])
            ratios = [v/u for u,v in zip(x,y)]
            def before(a,b):
                return int(a[method])+int(a[method+'_plus'])<int(b[method])-int(b[method+'_minus'])
            rows.append(dict(group=group,method=method,n=len(pairs),pos=sum(v>1 for v in ratios),
                             tie=ratios.count(1),neg=sum(v<1 for v in ratios),
                             strict_pos=sum(before(a,b) for a,b in pairs),
                             strict_neg=sum(before(b,a) for a,b in pairs),
                             med1=median(x),med2=median(y),q10=quantile(ratios,10),
                             q50=median(ratios),q90=quantile(ratios,90)))
    write('-order',rows)


def signs(a,b):
    return (a>b)-(a<b)


def limits(a,b,prefix,k):
    def span(x):
        if prefix=='ir':
            return x['ir']-k*x['err'],x['ir']+k*x['err']
        if not k:
            return x[prefix],x[prefix]
        return x[prefix+str(k)+'lo'],x[prefix+str(k)+'hi']
    u,v = span(a)
    w,t = span(b)
    return signs(u,t),signs(v,w)


def rank(x):
    s = sorted(x)
    return [bisect_left(s,v)+bisect_right(s,v)-len(x) for v in x]


def corr(x,y):
    u,v = rank(x),rank(y)
    return sum(a*b for a,b in zip(u,v))/sqrt(sum(a*a for a in u)*sum(b*b for b in v))


def score(items):
    # All comparisons of measured flux and median errors are integer comparisons.
    x,y,z = [[r[k] for r in items] for k in ('ir','b','a')]
    output = dict(n=len(x),before=corr(x,y),after=corr(x,z))
    for k in (0,1,2):
        low,high = 0,0
        for a,b in combinations(items,2):
            ir = limits(a,b,'ir',k)
            m,p = limits(a,b,'b',k)
            n,q = limits(a,b,'a',k)
            vals = [v*w for v in ir for w in (m-q,p-n)]
            low += min(vals)
            high += max(vals)
        if k:
            output['lo'+str(k)],output['hi'+str(k)] = low,high
        else:
            assert low==high
            output['diff'] = low
    return output


def direction(objects):
    data = defaultdict(list)
    for row in csvdata('-windows'):
        k = (row['id'],row['band'],int(row['lag']),int(row['width']))
        data[k].append({t:int(Decimal(s)*100000) for t,s in row.items()
                        if t not in ('id','band','lag','width','mjd','nb','na')})
    indiv,by = [],defaultdict(list)
    for (ident,band,lag,width),items in data.items():
        v = score(items)
        indiv.append(dict(id=ident,band=band,lag=lag,width=width,**v))
        for group in groups(objects[ident]):
            by[group,band,lag,width].append(v)
    rows = []
    for group,band,lag,width in product(('all','sample1','sample2','analog'),BANDS,LAGS,WIDTHS):
        r = by[group,band,lag,width]
        def med(key):
            return median(x[key] for x in r) if r else ''
        rows.append(dict(group=group,band=band,lag=lag,width=width,n=len(r),
                         before=med('before'),after=med('after'),
                         rho_pos=sum(x['before']>x['after'] for x in r),
                         pos=sum(x['diff']>0 for x in r),tie=sum(x['diff']==0 for x in r),
                         pos1=sum(x['lo1']>0 for x in r),neg1=sum(x['hi1']<0 for x in r),
                         pos2=sum(x['lo2']>0 for x in r),neg2=sum(x['hi2']<0 for x in r)))
    write('-direction',indiv)
    write('-scan',rows)


if __name__=='__main__':
    if len(sys.argv)==2:
        parse(*load(sys.argv[1]))
    obj = {r['id']:r for r in csvdata('')}
    ordering(obj)
    direction(obj)
