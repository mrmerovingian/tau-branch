"""3C 273 ZTF DR24. Estimate g-r off each tested UTC day and check PS1 DR2."""
import argparse
import csv
import math
from collections import defaultdict
from datetime import date, timedelta
from decimal import Decimal
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path
from statistics import median
from subprocess import run

DATA = Path(__file__).resolve().parents[1]/'data'
QUASAR = ('473101200004287','473201200005489')
ZTF = 'https://irsa.ipac.caltech.edu/cgi-bin/ZTF/nph_light_curves?POS=CIRCLE+'
PS1 = ('https://catalogs.mast.stsci.edu/api/v0.1/panstarrs/dr2/mean.csv?ra=187.277915'
       '&dec=2.052388&radius=0.155&nDetections.gte=2&columns=[objid,ramean,decmean,'
       'ndetections,ng,nr,gmeanpsfmag,rmeanpsfmag,gmeanpsfmagerr,rmeanpsfmagerr,'
       'gmeanpsfmagnpt,rmeanpsfmagnpt,qualityflag,objinfoflag,gqfperfect,rqfperfect,'
       'gflags,rflags,gmeanpsfmagstd,rmeanpsfmagstd]'
       '&pagesize=30000')
EXTRA = {
    '4653':'187.3103910+2.1589075', '4808':'187.3549246+2.1391680',
    '5413':'187.2829203+2.0601010', '6253':'187.2474058+1.9584818',
    '6276':'187.3826050+1.9551192', '6528':'187.2710765+1.9228483',
    '18577':'187.2185299+1.9664578',
}


def sources():
    end = '&FORMAT=CSV&COLLECTION=ztf_dr24'
    for band in 'gr':
        yield 'rapid-control-'+band, ZTF+'187.277915+2.052388+0.15&BANDNAME='+band+'&MAG=12.5+16.5'+end
    yield 'rapid-colour-extra', ZTF+'187.2848956+2.0050852+0.00055&BANDNAME=r'+end
    for key,pos in EXTRA.items():
        yield 'field-colour-g'+key, ZTF+pos+'+0.00055&BANDNAME=g'+end
    yield 'field-colour-ps1flags', PS1


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def emit(name,rows):
    out = DATA/(name+'.csv')
    if out.exists():
        if read(out)!=[{k:str(v) for k,v in r.items()} for r in rows]:
            raise ValueError('Results changed: '+name)
        return
    with out.open('w',newline='') as f:
        w = csv.DictWriter(f,fieldnames=rows[0],lineterminator='\n')
        w.writeheader()
        w.writerows(rows)


def extract(folder,fetch,meta,refs):
    for name,url in sources():
        path = folder/(name+'.csv')
        if fetch and not path.exists():
            folder.mkdir(parents=True,exist_ok=True)
            run(['curl','-fsSLg','--proto','=https','--max-time','180','--retry','1',
                 '--output',str(path),url],check=True)
    raw = {}
    for name,_ in sources():
        if name.endswith('ps1flags'):
            continue
        for r in read(folder/(name+'.csv')):
            e,o = r['expid'],r['oid']
            if e not in meta or r['catflags']!='0':
                continue
            if tuple(int(r[k],0) for k in ('field','ccdid','qid'))!=(473,1,2):
                continue
            m = meta[e]
            assert (e,o) not in raw and r['filtercode']=='z'+m['band']
            assert r['mjd']==m['mjd'] and r['clrcoeff']==m['clrcoeff']
            assert r['exptime']=='30' and F(r['magerr'])>0
            raw[e,o] = dict(band=m['band'],**{k:r[k] for k in ('oid','expid','mag','magerr','ra','dec')})
    for r in list(meta.values())+refs:
        v = raw.pop((r['expid'],r['oid']))
        assert all(r[k]==value for k,value in v.items())
    return [raw[k] for k in sorted(raw,key=lambda x:(x[1],int(x[0])))]


def distance(a,b):
    return 3600*math.hypot((a[0]-b[0])*math.cos(math.radians(a[1])),a[1]-b[1])


def match(groups):
    # One physical position may have different ZTF IDs in the two filters.
    pos = {o:tuple(median(float(r[k]) for r in group) for k in ('ra','dec'))
           for o,group in groups.items()}
    pair = {}
    for o,xy in pos.items():
        near = [i for i,p in pos.items() if distance(xy,p)<1]
        assert len(near)==len({groups[i][0]['band'] for i in near})
        pair[o] = tuple(next((i for i in near if groups[i][0]['band']==b),'') for b in 'gr')
    assert all(pair[i]==v for v in pair.values() for i in v if i)
    return pair,{p:pos[p[0] or p[1]] for p in sorted(set(pair.values()))}


def ps1(folder,centres):
    path = folder/'field-colour-ps1flags.csv' if folder else DATA/'field-colour-ps1.csv'
    keys = PS1.split('columns=[')[1].split(']')[0].split(',')
    catalog = [(r,(float(r['ramean']),float(r['decmean']))) for r in read(path)]
    assert len(catalog)<30000
    selected = []
    for (g,r),xy in centres.items():
        near = sorted((distance(xy,p),s['objid'],s) for s,p in catalog if distance(xy,p)<1)
        assert near
        for sep,_,m in near:
            flag = int(m['qualityflag'])
            ok = len(near)==1 and flag&4 and not flag&195
            ok = bool(ok and all(int(m[b+'meanpsfmagnpt'])>=3 and
                      0<F(m[b+'meanpsfmagerr'])<=F('0.02') and F(m[b+'qfperfect'])>=F('0.95')
                      and int(m[b+'flags'])&0x110==0x110 and not int(m[b+'flags'])&0x1000004
                      and F(m[b+'meanpsfmag'])>0 for b in 'gr'))
            c = Decimal(m['gmeanpsfmag'])-Decimal(m['rmeanpsfmag'])
            selected.append(dict(g_oid=g,r_oid=r,sep_arcsec=f'{sep:.6f}',matches=len(near),
                                 accepted=int(ok),colour=str(c) if ok else '',
                                 **{k:m[k] for k in keys}))
    return selected


def daily(meta,groups,pair,allowed):
    by = defaultdict(lambda: defaultdict(list))
    for oid in pair:
        for r in groups.get(oid,[]):
            e = r['expid']
            if allowed is None or e in allowed:
                m = meta[e]
                by[int(F(m['mjd']))][m['band']].append((F(m['hjd']),e,F(r['mag'])))
    result = {}
    for day,z in by.items():
        if 'g' in z and 'r' in z:
            _,g,r,x,y = min((abs(t-u),a,b,x,y) for t,a,x in z['g'] for u,b,y in z['r'])
            result[day] = (x-y)/(1-F(meta[g]['clrcoeff'])+F(meta[r]['clrcoeff']))
    return result


def year(d):
    return (date(1858,11,17)+timedelta(days=d)).year


def lookup(values):
    # Only deletion of one UTC day. Store positions to compute the median in O(1).
    a = sorted((v,d) for d,v in values.items())
    ix = {d:i for i,(_,d) in enumerate(a)}
    def without(d):
        n = len(a)-(d in ix)
        if not n:
            return '',0
        pos = ix.get(d,n)
        def at(j):
            return a[j+(pos<=j)][0]
        return (at((n-1)//2)+at(n//2))/2,n
    return without


def sensitivity(rows,refs,meta):
    """Bound each shift in Chebyshev distance by centring each star separately."""
    sources = defaultdict(list)
    for r in refs+list(meta.values()):
        m = meta[r['expid']]
        sources[int(F(m['mjd'])),r['band'],r['oid']].append((F(m['clrcoeff']),F(r['magerr'])))
    limits = defaultdict(F)
    for r in rows:
        day,b,o = r['mjd'],r['band'],r['oid']
        obs = sources[day,b,o]
        c = F(r['global'] or r['ps1'])
        for u in ('mag','catalogue'):
            spread = max((abs(a-bb)/(s+t if u=='catalogue' else 2)
                          for (a,s),(bb,t) in combinations(obs,2)),default=F(0))
            for mode in ('annual','repeat','ps1'):
                gap = abs(F(r[mode] or c)-c)*spread
                key = day,b,u,mode
                limits[key] = max(limits[key],gap)
    return limits


def build(folder=None,fetch=False):
    meta = {m['expid']:m for m in read(DATA/'dense-observed.csv')}
    refs = read(DATA/'rapid-controls.csv')
    extra = extract(folder,fetch,meta,refs) if folder else read(DATA/'field-colour-extra.csv')
    emit('field-colour-extra',extra)
    groups = defaultdict(list)
    for r in refs+extra+list(meta.values()):
        groups[r['oid']].append(r)
    pair,centres = match(groups)
    cat = ps1(folder,centres)
    emit('field-colour-ps1',cat)
    external = {(r['g_oid'],r['r_oid']):r['colour'] for r in cat if int(r['accepted'])}
    allowed = {r['expid'] for r in refs}
    keys = {(int(F(meta[r['expid']]['mjd'])),r['band'],r['oid']) for r in refs+[meta[e] for e in allowed]}
    dates = {p:daily(meta,groups,p,None) for p in centres}
    subset = {p:daily(meta,groups,p,allowed) if p!=QUASAR else dates[p] for p in centres}
    full = {k:lookup(v) for k,v in dates.items()}
    old = {k:lookup(v) for k,v in subset.items()}
    annual = {(p,y):lookup({d:v for d,v in group.items() if year(d)==y})
              for p,group in dates.items() for y in {year(t[0]) for t in keys}}
    rows = []
    for day,band,oid in sorted(keys):
        p = pair[oid]
        c,n = full[p](day)
        a,h = annual[p,year(day)](day)
        r,k = old[p](day)
        rows.append(dict(zip('mjd band oid global annual n_global n_annual ps1 repeat n_repeat'.split(),
                         (day,band,oid,c,a,n,h,external.get(p,''),r,k))))
    emit('field-colour',rows)
    diff = [median(dates[p].values())-F(v) for p,v in external.items() if dates[p] and p!=QUASAR]
    print(f'{len(rows)} estimates, {len(centres)-1} controls, {sum(map(len,dates.values()))} pairs')
    print('Unfilled:',{k:sum(r[k]=='' for r in rows) for k in ('global','annual','ps1','repeat')})
    print(len(diff),'PS1 comparisons: median, median absolute, max absolute',
          *map(float,(median(diff),median(map(abs,diff)),max(map(abs,diff)))))
    limits = sensitivity(rows,refs,meta)
    for mode in ('annual','repeat','ps1'):
        for unit in ('mag','catalogue'):
            print(mode,unit,'g,r upper bounds:',*(float(max(value for (_,b,u,m),value in limits.items()
                   if b==band and u==unit and m==mode)) for band in 'gr'))
    return rows


if __name__=='__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--source',type=Path)
    cli.add_argument('--fetch',action='store_true')
    args = cli.parse_args()
    if args.fetch and not args.source:
        cli.error('--fetch requires a directory given by --source')
    build(args.source,args.fetch)
