"""ZTF single-image photometry at fixed sky coordinates, without target detection cuts."""
import argparse
import csv
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
from math import sqrt
from pathlib import Path
from statistics import mean, median, stdev
import subprocess

DATA=Path(__file__).resolve().parents[1]/'data'
CENTER='32.30011,0.78862'
META='https://irsa.ipac.caltech.edu/ibe/search/ztf/products/sci?POS='+CENTER+'&CT=ipac_table'
CONE_URL='https://irsa.ipac.caltech.edu/cgi-bin/ZTF/nph_light_curves?POS=CIRCLE+{}+0.000555555555556&FORMAT=CSV&COLLECTION=ztf_dr24'
REF_POINTS=('32.289178020+0.803563560','32.292708030+0.782396870')
TILES='https://irsa.ipac.caltech.edu/ibe/data/ztf/products/sci/'
FIELDS='pid expid filefracday obsjd field ccdid qid filtercode exptime infobits seeing maglimit'.split()
COORDS=[(32.30011,.78862),(32.289178020,.803563560),(32.292708030,.782396870)]
PS1={'g':(21.0444,14.2389,19.6160),'r':(20.2662,13.8522,18.3689)}


def load(filename):
    with (DATA/(filename+'.csv')).open() as f:
        return list(csv.DictReader(f))


def save(suffix,rows):
    with (DATA/('j0209-selection'+suffix+'.csv')).open('w',newline='') as f:
        w=csv.DictWriter(f,list(rows[0]),lineterminator='\n')
        w.writeheader()
        for r in rows:
            w.writerow({k:format(v,'.13g') if isinstance(v,float) else v for k,v in r.items()})


def url(r):
    d=r['filefracday']
    name=f"ztf_{d}_000400_{r['filtercode']}_c13_o_q2_sciimg.fits"
    return TILES+f'{d[:4]}/{d[4:8]}/{d[8:]}/'+name+'?center='+CENTER+'&size=180arcsec&gzip=false'


def metadata(path):
    h=path.read_text().splitlines()
    i=next(i for i,l in enumerate(h) if l.startswith('|'))
    p=[k for k,c in enumerate(h[i]) if c=='|']
    out=[]
    for line in h[i+4:]:
        if not line.strip():
            continue
        r={h[i][a+1:b].strip():line[a:b].strip() for a,b in zip(p,p[1:])}
        d=r['filefracday']
        if (r['field'],r['ccdid'],r['qid'])==('400','13','2') and r['filtercode'] in ('zg','zr') and '2018'<=d[:4]<='2024' and int(d[4:6])>=7:
            out.append({k:r[k] for k in FIELDS})
    return sorted(out,key=lambda r:r['filefracday'])


def choose(rows):
    out=[]
    for year in range(2018,2025):
        for band in ['g','r']:
            first={}
            for r in rows:
                if int(r['filefracday'][:4])!=year or r['filtercode']!='z'+band:
                    continue
                if int(r['infobits']) or float(r['exptime'])!=30:
                    continue
                if float(r['seeing'])<=3 and float(r['maglimit'])>=20:
                    first.setdefault(r['filefracday'][:8],r)
            days=sorted(first)
            assert len(days)>=10
            out.extend(first[days[(2*i+1)*len(days)//20]] for i in range(10))
    return out


def download(uri,path):
    if path.exists() and (path.suffix!='.fits' or path.read_bytes().startswith(b'SIMPLE')):
        return
    body=subprocess.check_output(['curl','-fsSL','--max-time','75','--retry','2',uri])
    if path.suffix=='.fits' and not body.startswith(b'SIMPLE'):
        raise ValueError(uri)
    path.write_bytes(body)


def retrieve(cache):
    cache.mkdir(parents=True,exist_ok=True)
    download(META,cache/'images.tbl')
    for oid in ('400113200005667','400213200002707'):
        download('https://irsa.ipac.caltech.edu/cgi-bin/ZTF/nph_light_curves?ID='+oid+'&FORMAT=CSV&COLLECTION=ztf_dr24',cache/(oid+'.csv'))
    for coord in REF_POINTS:
        download(CONE_URL.format(coord),cache/(coord+'.csv'))
    selected=choose(metadata(cache/'images.tbl'))
    def get(r):
        try:
            download(url(r),cache/(r['filefracday']+'.fits'))
            return 0
        except (subprocess.CalledProcessError,ValueError):
            print('Failed:',r['filefracday'],flush=True)
            return 1
    failed=0
    with ThreadPoolExecutor(1) as pool:
        for i,skipped in enumerate(pool.map(get,selected),1):
            failed+=skipped
            if i%20==0:
                print('Cutouts',i-failed,'of',i,flush=True)
    if failed:
        raise RuntimeError(f'{failed} downloads failed. Retry with the same cache.')


def get_catalogs(cache):
    catalog={}
    for oid in ('400113200005667','400213200002707'):
        with (cache/(oid+'.csv')).open() as f:
            for r in csv.DictReader(f):
                assert r['oid']==oid and r['expid'] not in catalog
                catalog[r['expid']]=r
    assert len(catalog)==540
    return catalog


def ap(im, x, y, radius, gain):
    """Fractional pixel areas by 20x20 midpoints. Never search for a local maximum."""
    import numpy as np
    i,j=round(float(x)),round(float(y))
    cut=im[j-11:j+12,i-11:i+12].astype(float)
    assert cut.shape==(23,23)
    v,u=np.indices(cut.shape,dtype=float)
    v+=j-11-y
    u+=i-11-x
    r2=u**2+v**2
    sky=cut[(r2>=49)&(r2<100)]
    assert np.all(np.isfinite(sky)) and np.all(np.isfinite(cut[r2<36]))
    bg=np.median(sky)
    mad=np.median(abs(sky-bg))*1.4826022185
    inside=r2<=(radius+.71)**2
    offsets=(np.arange(20)+.5)/20-.5
    xs=(u[inside,None]+offsets)**2
    ys=(v[inside,None]+offsets)**2
    weights=((xs[:,:,None]+ys[:,None,:])<=radius**2).mean(axis=(1,2))
    net=float(weights @ (cut[inside]-bg))
    var=mad**2*(weights@weights+np.pi*weights.sum()**2/(2*len(sky)))+max(net,0.)/gain
    return net,sqrt(var),float(bg),float(mad)


def phot(r,file,catalog,clean):
    import numpy as np
    from astropy.io import fits
    from astropy.wcs import WCS
    im,h=fits.getdata(file,header=True)
    band=r['filtercode'][1]
    expid=r['expid']
    assert (str(h['EXPID']),int(h['FIELDID']),int(h['CCDID']),int(h['QID']))==(expid,400,13,2)
    assert h['FILTER']=='ZTF_'+band and h['EXPTIME']==30 and h['PCOLOR'].replace(' ','').lower()=='g-r'
    assert abs(float(r['obsjd'])-2400000.5-h['OBSMJD'])<1.e-5
    coords=WCS(h).all_world2pix(COORDS,0)
    for x,y in coords:
        i,j=round(x),round(y)
        assert np.nanmax(im[j-5:j+6,i-5:i+6])<h['SATURATE']
    ratios=[]
    for radius,apcor in [(2,'APCOR3'),(3,'APCOR4'),(5,'APCOR5')]:
        measure=[ap(im,x,y,radius,h['GAIN']) for x,y in coords]
        scale=3631000*10**(-.4*(h['MAGZP']+h[apcor]))
        ratios.append([v[0]*scale for v in measure])
        if radius==3:
            (q,e,bg,scatter),ref,red=measure
            flux=q*scale
            err=e*scale
            fref=ref[0]*scale
            fred=red[0]*scale
            cref=(PS1['g'][0]-PS1['r'][0])-(PS1['g'][1]-PS1['r'][1])
            rel=q/ref[0]*3631000*10**(-.4*(PS1[band][1]+h['CLRCOEFF']*cref))
    point=catalog.get(expid)
    if point:
        assert r['filefracday']==point['filefracday']
        psf=3631000*10**(-.4*float(point['mag']))
    else:
        psf=''
    oid=point['oid'] if point else ''
    return dict(year=r['filefracday'][:4],band=band,mjd=h['OBSMJD']+15/86400,expid=expid,
                pid=r['pid'],fid=h['FILTERID'],filefracday=r['filefracday'],
                flux=flux,err=err,psf=psf,detected=int(point is not None),clean=int(expid in clean),
                refcat=r['refcat'],redcat=r['redcat'],
                small=ratios[0][0],large=ratios[2][0],relative=rel,ref=fref,red=fred,
                x=float(coords[0,0]),y=float(coords[0,1]),ra=COORDS[0][0],dec=COORDS[0][1],
                scale=h['PIXSCALX'],zp=h['MAGZP'],rms=h['MAGZPRMS'],color=h['CLRCOEFF'],
                apcor=h['APCOR4'],gain=h['GAIN'],net=q,bg=bg,scatter=scatter,
                seeing=h['SEEING'],limit=h['MAGLIM'],oid=oid,mag=point['mag'] if point else '',
                magerr=point['magerr'] if point else '',catflags=point['catflags'] if point else '',
                sha256=sha256(file.read_bytes()).hexdigest())


def measure(cache,preview=False):
    meta=metadata(cache/'images.tbl')
    chosen=choose(meta)
    catalog=get_catalogs(cache)
    for coord,field in zip(REF_POINTS,['refcat','redcat']):
        with (cache/(coord+'.csv')).open() as f:
            others={r['expid']:r for r in csv.DictReader(f) if r['field']=='400' and r['filtercode'] in ('zg','zr')}
        for row in meta:
            obs=others.get(row['expid'])
            row[field]=int(obs is not None)
            if obs:
                assert row['filefracday']==obs['filefracday']
    clean={r['expid'] for r in load('j0209-ztf')}
    records=[]
    for r in chosen:
        name=cache/(r['filefracday']+'.fits')
        if preview and not name.is_file():
            continue
        records.append(phot(r,name,catalog,clean))
    if not preview:
        assert len(records)==140
        if (DATA/'j0209-selection.csv').exists():
            old={r['expid']:r['sha256'] for r in load('j0209-selection')}
            if old!={r['expid']:r['sha256'] for r in records}:
                raise ValueError('Changed FITS or selection. Check source before use.')
        for row in meta:
            p=catalog.get(row['expid'],{})
            row.update(detected=int(bool(p)),oid=p.get('oid',''),mag=p.get('mag',''))
        save('-log',meta)
        save('',records)
    return records


def summarize(records):
    rows=[]
    for year in range(2018,2025):
        for band in ('g','r'):
            raw=[r for r in records if int(r['year'])==year and r['band']==band]
            assert len(raw)==10
            seen=[r for r in raw if int(r['detected'])]
            missing=[r for r in raw if not int(r['detected'])]
            def average(column,subset=raw):
                return mean(float(r[column]) for r in subset) if subset else ''
            rows.append(dict(year=year,band=band,n=len(raw),detected=len(seen),clean=sum(int(r['clean']) for r in raw),
                             flux=average('flux'),err=stdev(float(r['flux']) for r in raw)/sqrt(len(raw)),
                             median=median(float(r['flux']) for r in raw),small=average('small'),large=average('large'),
                             relative=average('relative'),ref=average('ref'),red=average('red'),
                             psf=average('psf',seen),hit=average('flux',seen),miss=average('flux',missing),
                             refcat=sum(int(r['refcat']) for r in raw),
                             absent=average('flux',[r for r in missing if int(r['refcat'])])))
    save('-years',rows)
    trends=[]
    for band in ('g','r'):
        part=[r for r in rows if r['band']==band]
        for k in ('flux','median','small','large','relative','ref','red','psf'):
            series=[r[k] for r in part]
            print(band,k,'2018-19 to 2020-24, %',round(100*(mean(series[2:])/mean(series[:2])-1),3),
                  ', 2019 to 2020-24',round(100*(mean(series[2:])/series[1]-1),3))
        subset=[r for r in records if r['band']==band]
        y=[float(r['flux']) for r in subset if int(r['detected'])]
        n=[float(r['flux']) for r in subset if not int(r['detected'])]
        print(band,'catalog-linked',len(y),mean(y),'unlinked',len(n),mean(n))
        seasons=[[float(r['flux']) for r in subset if int(r['year'])==year] for year in range(2018,2025)]
        for metric,a,b in [('rise',seasons[:1],seasons[1:2]),('future',seasons[:2],seasons[2:])]:
            early,late=mean(map(mean,a)),mean(map(mean,b))
            def low(values):
                return (sum(values)-max(values))/(len(values)-1)
            def high(values):
                return (sum(values)-min(values))/(len(values)-1)
            trends.append(dict(band=band,metric=metric,early=early,late=late,ratio=late/early,
                               lo=mean(map(low,b))/mean(map(high,a)),hi=mean(map(high,b))/mean(map(low,a))))
    save('-trend',trends)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    g=parser.add_mutually_exclusive_group()
    g.add_argument('--fetch',type=Path,help='Cache directory for IRSA tables and 140 selected cutouts')
    g.add_argument('--cache',type=Path,help='Recompute photometry from cached inputs')
    args=parser.parse_args()
    if args.fetch:
        retrieve(args.fetch)
    if args.cache or args.fetch:
        measure(args.cache or args.fetch)
    summarize(load('j0209-selection'))


if __name__=='__main__':
    main()
