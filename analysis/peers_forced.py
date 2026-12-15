"""Legacy Surveys DR11 unWISE light curves at optical positions in Stripe 82."""
from collections import defaultdict
from csv import DictWriter
from hashlib import sha256
from io import BytesIO
from math import cos,hypot,radians,sqrt
from pathlib import Path
from statistics import median
import subprocess
from time import sleep

if __package__:
    from .echo_peers import TARGET,YANG,quasar_positions,fixed,read
else:
    from echo_peers import TARGET,YANG,quasar_positions,fixed,read

DATA=Path(__file__).resolve().parents[1]/'data'
SOURCE='https://www.legacysurvey.org/viewer/ls-dr11/cat.fits'
K=0.003631
CUT=58847
SAMPLE=[r for r in fixed() if r['group']!='six']


def url(ra,dec):
    w=8/3600.
    return SOURCE+f'?ralo={ra-w:.8f}&rahi={ra+w:.8f}&declo={dec-w:.8f}&dechi={dec+w:.8f}'


def get(url):
    return subprocess.check_output(['curl','-fsSL','--retry','1','--max-time','60',url])


def fetch(cache):
    cache.mkdir(exist_ok=True,parents=True)
    if not (cache/'yang.tsv').exists():
        (cache/'yang.tsv').write_bytes(get(YANG))
    pos=quasar_positions(cache,SAMPLE)
    for s in SAMPLE:
        i=s['id']
        path=cache/(i+'.fits')
        if path.exists():
            continue
        try:
            b=get(url(*map(float,pos[i])))
            if not b.startswith(b'SIMPLE  =') or len(b)%2880:
                raise ValueError('Not a complete FITS table')
            path.write_bytes(b)
            print(i,len(b),flush=True)
        except (subprocess.CalledProcessError,ValueError) as err:
            print('No FITS',i,err,flush=True)
        sleep(1.5)


def distance(ra,dec,obj):
    return 3600*hypot((obj['ra']-ra)*cos(radians(dec)),obj['dec']-dec)


def extract(cache):
    from astropy.io import fits
    pos=quasar_positions(cache,SAMPLE)
    sources=[]
    data=[]
    others=[]
    for s in SAMPLE:
        i=s['id']
        ra,dec=map(float,pos[i])
        raw=(cache/(i+'.fits')).read_bytes()
        with fits.open(BytesIO(raw)) as hdu:
            objects=[o for o in hdu[1].data if o['brick_primary'] and o['type']!='DUP']
            main=min(objects,key=lambda o:distance(ra,dec,o))
            assert sum(distance(ra,dec,o)<.3 for o in objects)==1
            near=lambda o: distance(main['ra'],main['dec'],o)
            allsix=sorted([o for o in objects if near(o)<=6],key=near)
            assert allsix[0] is main
            for k,o in enumerate(allsix):
                assert o['brickid']==main['brickid']
                sources.append(dict(id=i,k=k,ls_id=str(o['ls_id_dr11']),brick=o['brickname'],
                            objid=int(o['objid']),release=int(o['release']),type=o['type'],
                            ra=float(o['ra']),dec=float(o['dec']),d=float(near(o)),
                            ra0=ra,dec0=dec,sep=float(distance(ra,dec,o)),tile=o['wise_coadd_id'],
                            mask1=int(o['wisemask_w1']),mask2=int(o['wisemask_w2']),
                            empty=' '.join(str(int(z)) for z,n,m in zip(o['lc_epoch_index_w1'],
                                        o['lc_nobs_w1'],o['lc_nobs_w2']) if z>=0 and min(n,m)==0),
                            sha256=sha256(raw).hexdigest() if not k else ''))
            for j in range(25):
                for band in ('W1','W2'):
                    def value(o,key):
                        return o['lc_'+key+'_'+band.lower()][j]
                    epoch=int(value(main,'epoch_index'))
                    if epoch<0:
                        assert value(main,'nobs')==value(main,'flux_ivar')==0
                        continue
                    if min(main['lc_nobs_w1'][j],main['lc_nobs_w2'][j])==0:
                        assert min(main['lc_flux_ivar_w1'][j],main['lc_flux_ivar_w2'][j])==0
                        continue
                    assert value(main,'nobs')>0 and value(main,'flux_ivar')>0
                    for k,o in enumerate(allsix):
                        assert value(o,'epoch_index')==epoch
                        assert value(o,'nobs')>0 and value(o,'flux_ivar')>0
                        assert abs(value(o,'mjd')-value(main,'mjd'))<5
                        if k:
                            others.append(dict(id=i,k=k,epoch=epoch,band=band,
                                               raw=float(value(o,'flux'))))
                    data.append(dict(id=i,epoch=epoch,band=band,mjd=float(value(main,'mjd')),
                                    n=int(value(main,'nobs')),raw=float(value(main,'flux')),
                                    ivar=float(value(main,'flux_ivar')),
                                    fracflux=float(value(main,'fracflux')),
                                    rchisq=float(value(main,'rchisq'))))
    return sources,data,others


def write(suffix,rows):
    path=DATA/('peers-forced'+suffix+'.csv')
    with path.open('w',newline='') as f:
        w=DictWriter(f,list(rows[0]),lineterminator='\n')
        w.writeheader()
        w.writerows(rows)


def reload():
    cols=('id','epoch','band','mjd','n','raw','ivar','fracflux','rchisq')
    data=[]
    for row in read('peers-forced'):
        values={}
        for key in cols:
            dtype=str if key in ('id','band') else int if key in ('epoch','n') else float
            values[key]=dtype(row[key])
        data.append(values)
    return read('peers-forced-sources'),data,read('peers-forced-near')


def combine(data,others):
    groups=defaultdict(float)
    for r in others:
        groups[r['id'],int(r['epoch']),r['band']]+=float(r['raw'])
    rows=[]
    assert len(data)%2==0
    for x,y in zip(data[::2],data[1::2]):
        assert x['id']==y['id'] and x['epoch']==y['epoch']
        assert (x['band'],y['band'])==('W1','W2')
        lo,hi=sorted((x['mjd'],y['mjd']))
        assert hi-lo<10 and (lo>56000)==(hi>56000)
        assert (hi>CUT)==(lo>CUT)
        for q in (x,y):
            f=q['raw']*K
            g=(q['raw']+groups[q['id'],q['epoch'],q['band']])*K
            rows.append(dict(id=q['id'],epoch=q['epoch'],band=q['band'],mjd=q['mjd'],
                             flux=f,err=K/sqrt(q['ivar']),n=q['n'],late=int(lo>CUT),
                             use=int(allowed(lo,hi,7)),season=q['epoch']%2,
                             fracflux=q['fracflux'],rchisq=q['rchisq'],group_flux=g,
                             raw=q['raw'],ivar=q['ivar']))
    return rows


def allowed(lo,hi,pad):
    return lo>56000 and (hi<CUT-pad or lo>CUT+pad)


def evaluate(rows,key='flux',seasons=False):
    ratios=[]
    floors=[]
    for b in ('W1','W2'):
        for season in ([0,1] if seasons else [None]):
            points=[r for r in rows if r['band']==b and (season is None or season==r['season'])]
            early=[r[key] for r in points if not r['late']]
            late=[r[key] for r in points if r['late']]
            ref=median(early)
            assert ref>0
            ratios.append(median(late)/ref-1)
            floors.append(min(late)/ref-1)
    return ratios,min(floors)


def compare(rows,sources):
    results=[]
    for s in SAMPLE:
        i=s['id']
        full=[r for r in rows if r['id']==i]
        subset=[r for r in full if r['use']]
        early=sum(r['late']==0 for r in subset)//2
        late=len(subset)//2-early
        assert early>=8 and late>=5
        r,m=evaluate(subset)
        a,v=evaluate(subset,seasons=True)
        g,t=evaluate(subset,'group_flux')
        result=dict(id=i,early=early,late=late,rise1=r[0],rise2=r[1],gain=min(r),above=int(m>0),
                    season_gain=min(a),season_above=int(v>0),group_gain=min(g),group_above=int(t>0),
                    floor=m,season_floor=v,group_floor=t,season10=a[0],season11=a[1],season20=a[2],
                    season21=a[3],group1=g[0],group2=g[1],components=sum(u['id']==i for u in sources))
        for pad in (1,30):
            ok=[]
            for x,y in zip(full[::2],full[1::2]):
                if allowed(min(x['mjd'],y['mjd']),max(x['mjd'],y['mjd']),pad):
                    ok.extend([x,y])
            a,v=evaluate(ok)
            result['gain'+str(pad)]=min(a)
            result['above'+str(pad)]=int(v>0)
        results.append(result)
    return results


def show(results):
    target=results[0]
    peers=results[1:]
    print(target)
    for mode in ('gain','season_gain','group_gain','gain1','gain30'):
        flag=mode.replace('gain','above')
        print(mode,'controls >= J0209',sum(x[mode]>=target[mode] for x in peers),
              'all late > baseline',sum(x[flag] for x in peers),
              'both',sum(x[flag] and x[mode]>=target[mode] for x in peers))
        print('top 5',[(x['id'],round(x[mode],4)) for x in sorted(peers,key=lambda x:-x[mode])[:5]])


def tolerance(rows):
    """Largest common factor multiplying the error bars before a sign can be lost."""
    from decimal import Decimal as D, localcontext
    result=[]
    with localcontext() as ctx:
        ctx.prec=55
        for s in SAMPLE:
            i=s['id']
            for split in (0,1):
                groups=defaultdict(lambda:[[],[]])
                for r in rows:
                    if r['id']==i and r['use']:
                        groups[r['band'],r['season']*split][r['late']].append(
                            (D(str(r['flux'])),D(str(r['err']))))
                def gap(k):
                    return min(min(x-k*e for x,e in b)-median(x+k*e for x,e in a)
                               for a,b in groups.values())
                if gap(0)<=0:
                    continue
                scale=10**8
                l,h=0,scale
                while gap(D(h)/scale)>0:
                    h*=2
                while h-l>1:
                    m=(h+l)//2
                    if gap(D(m)/scale)>0:
                        l=m
                    else:
                        h=m
                result.append(dict(id=i,split=split,low=D(l)/scale,high=D(h)/scale,
                                   gap1=gap(1),gap2=gap(2)))
    return result


def match_visits(rows):
    """Use L1b only after completing the independent DR11 extraction."""
    visits=defaultdict(list)
    for r in read('echo-peers-visits'):
        visits[r['id']].append(r)
    matched={(r['id'],r['epoch'],r['band']):float(r['flux']) for r in read('echo-peers-epochs')}
    strata=defaultdict(lambda:[[],[]])
    pairs=[]
    for x,y in zip(rows[::2],rows[1::2]):
        if not x['use']:
            continue
        i=x['id']
        u,=[v for v in visits[i] if max(abs(q['mjd']-(float(v['start'])+float(v['end']))/2)
                                          for q in (x,y))<=10]
        assert not int(u['cross']) and int(u['late'])==x['late']
        valid=int(u['valid'])
        if i!=TARGET:
            strata[i,x['season'],x['late']][valid].append((x['flux'],y['flux']))
        row=dict(id=i,epoch=x['epoch'],epoch_l1b=u['epoch'],season=x['season'],
                 late=x['late'],kept=valid,f1=x['flux'],f2=y['flux'])
        for q in (x,y):
            key='l1b'+q['band'][-1]
            row[key]=matched.get((i,u['epoch'],q['band']),'')
            assert bool(row[key])==bool(valid)
        pairs.append(row)
    assert len(set((p['id'],p['epoch_l1b']) for p in pairs))==len(pairs)
    ratios=[]
    for (i,s,t),(bad,ok) in strata.items():
        if bad and ok:
            r=dict(id=i,season=s,late=t,n_failed=len(bad),n_kept=len(ok))
            for b in (0,1):
                a=median(q[b] for q in bad)
                c=median(q[b] for q in ok)
                assert c>0
                r['ratio'+str(b+1)]=a/c
            ratios.append(r)
    print('Matched',len(pairs),'failed',sum(1-p['kept'] for p in pairs),'strata',len(ratios))
    for b in ('1','2'):
        values=defaultdict(list)
        for u in ratios:
            values[u['id']].append(u['ratio'+b])
        z=[median(w) for w in values.values()]
        print('W'+b,'below 1',sum(t<1 for t in z),'of',len(z),'median',median(z))
        for s in (0,1):
            z=[p['f'+b]/p['l1b'+b] for p in pairs if p['id']==TARGET and p['season']==s]
            print('J0209 DR11/L1b season',s,len(z),median(z))
    return pairs,ratios


def process(cache):
    sources,data,others=extract(cache) if cache else reload()
    rows=combine(data,others)
    results=compare(rows,sources)
    show(results)
    pairs,ratios=match_visits(rows)
    if cache:
        write('-sources',sources)
        write('-near',others)
        write('',rows)
    write('-rise',results)
    write('-match',pairs)
    write('-selection',ratios)
    write('-tolerance',tolerance(rows))


if __name__=='__main__':
    from argparse import ArgumentParser
    arg=ArgumentParser(description=__doc__)
    modes=arg.add_mutually_exclusive_group()
    modes.add_argument('--cache',type=Path)
    modes.add_argument('--fetch',type=Path)
    opts=arg.parse_args()
    if opts.fetch:
        fetch(opts.fetch)
    process(opts.fetch or opts.cache)
