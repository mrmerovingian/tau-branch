"""Independent selection, calibration, deletion bounds and optional FITS checks."""
import csv
from hashlib import sha256
from math import floor,isclose,sqrt
from pathlib import Path
from statistics import mean,median,stdev
import sys

DATA=Path(__file__).resolve().parents[1]/'data'


def read(suffix):
    with (DATA/('j0209-selection'+suffix+'.csv')).open() as f:
        return list(csv.DictReader(f))


def close(a,b):
    assert isclose(float(a),float(b),rel_tol=1.e-10,abs_tol=1.e-10),(a,b)


def fits_check(root,r):
    import numpy as np
    from astropy.io import fits
    from astropy.wcs import WCS
    p=root/(r['filefracday']+'.fits')
    assert sha256(p.read_bytes()).hexdigest()==r['sha256']
    im,h=fits.getdata(p,header=True)
    assert h['EXPID']==int(r['expid']) and h['FILTERID']==int(r['fid'])
    close(h['OBSMJD']+h['EXPTIME']/172800,r['mjd'])
    close(h['MAGZP'],r['zp'])
    close(h['APCOR4'],r['apcor'])
    w=WCS(h)
    for j,(ra,dec) in enumerate([(32.30011,.78862),(32.28917802,.80356356),(32.29270803,.78239687)]):
        x,y=w.wcs_world2pix([[ra,dec]],1)[0]-1
        if j==0:
            close(x,r['x'])
            close(y,r['y'])
        xi,yi=int(np.rint(x)),int(np.rint(y))
        dx=np.arange(xi-10,xi+11)-x
        dy=np.arange(yi-10,yi+11)-y
        roi=im[yi-10:yi+11,xi-10:xi+11].astype(float)
        rr=dy[:,None]**2+dx[None,:]**2
        sky=roi[(rr>=49)&(rr<100)]
        center=median(sky)
        assert np.isfinite(center) and np.max(roi[rr<25])<h['SATURATE']
        if j==0:
            close(center,r['bg'])
            close(median(abs(sky-center))*1.4826022185,r['scatter'])
        # Full oversampled central 13x13 patch, including all pixels on each edge.
        sub=(np.arange(260)+.5)/20-6.5
        d2=(sub+yi-y)[:,None]**2+(sub+xi-x)[None,:]**2
        for radius in ([2,3,5] if j==0 else [3]):
            frac=(d2<=radius*radius).reshape(13,20,13,20).sum(axis=(1,3))/400
            net=((roi[4:-4,4:-4]-center)*frac).sum()
            zp=h['MAGZP']+h['APCOR'+str({2:3,3:4,5:5}[radius])]
            flux=net*3631000/10**(.4*zp)
            name={2:'small',3:'flux',5:'large'}[radius] if not j else ['','ref','red'][j]
            close(flux,r[name])
            if j==0 and radius==3:
                close(net,r['net'])
                sky2=float(r['scatter'])**2*((frac*frac).sum()+np.pi*frac.sum()**2/2/len(sky))
                err=sqrt(sky2+max(0,net)/h['GAIN'])*3631000/10**(.4*zp)
                close(err,r['err'])


def main(cache=None):
    rows,log,annual,trends=map(read,['','-log','-years','-trend'])
    assert (len(rows),len(log),len(annual),len(trends))==(140,776,14,4)
    assert len({q['expid'] for q in rows})==len({q['sha256'] for q in rows})==140
    with (DATA/'j0209-ztf.csv').open() as f:
        clean={r['expid'] for r in csv.DictReader(f)}
    for a in annual:
        band,year=a['band'],a['year']
        subset=[r for r in rows if (r['band'],r['year'])==(band,year)]
        assert len(subset)==10
        dates={}
        for q in reversed(log):
            if q['filtercode']!='z'+band or q['filefracday'][:4]!=year:
                continue
            assert int(q['field'])==400 and q['ccdid']=='13' and q['qid']=='2' and int(q['filefracday'][4:6])>=7
            if float(q['exptime'])==30 and int(q['infobits'])==0 and float(q['seeing'])<=3 and float(q['maglimit'])>=20:
                dates[q['filefracday'][:8]]=q
        for i,r in enumerate(subset):
            q=dates[sorted(dates)[floor((i+.5)*len(dates)/10)]]
            for k in ('expid','pid','filefracday','detected','refcat','redcat','oid','mag'):
                assert q[k]==r[k]
            assert int(r['clean'])==(r['expid'] in clean)
            if r['detected']=='1':
                close(r['psf'],3631000/10**(.4*float(r['mag'])))
            else:
                assert r['psf']=='' and r['clean']=='0'
            close(r['flux'],3631000*float(r['net'])/10**(.4*(float(r['zp'])+float(r['apcor']))))
            ref_mag={'g':14.2389,'r':13.8522}[band]
            fref=3631000/10**(.4*(ref_mag+float(r['color'])*(.7782-.3867)))
            close(r['relative'],fref*float(r['flux'])/float(r['ref']))
            if cache:
                fits_check(cache,r)
        for k in ('clean','refcat','detected'):
            assert sum(int(r[k]) for r in subset)==int(a[k])
        for k in ('flux','small','large','relative','red','ref'):
            close(a[k],mean(float(v[k]) for v in subset))
        hit=[r for r in subset if r['detected']=='1']
        for target,source,seq in [('psf','psf',hit),('hit','flux',hit),
                                  ('miss','flux',[r for r in subset if r not in hit]),
                                  ('absent','flux',[r for r in subset if r not in hit and r['refcat']=='1'])]:
            if seq:
                close(a[target],mean(float(v[source]) for v in seq))
            else:
                assert a[target]==''
        close(a['err'],stdev(float(v['flux']) for v in subset)/sqrt(10))
        close(a['median'],median(float(v['flux']) for v in subset))
    for r in trends:
        by_year=[]
        for year in range(2018,2025):
            flux=[float(q['flux']) for q in rows if q['year']==str(year) and q['band']==r['band']]
            leave_one=[mean(flux[:j]+flux[j+1:]) for j in range(10)]
            by_year.append((mean(flux),min(leave_one),max(leave_one)))
        a,b=(by_year[:1],by_year[1:2]) if r['metric']=='rise' else (by_year[:2],by_year[2:])
        ma,mb=map(lambda arr:list(map(mean,zip(*arr))),(a,b))
        for k,expected in zip(('early','late','ratio','lo','hi'),(ma[0],mb[0],mb[0]/ma[0],mb[1]/ma[2],mb[2]/ma[1])):
            close(r[k],expected)
    print('ZTF: 776 metadata rows, 140 cutouts, 14 seasons, 4 deletion bounds checked.',
          'FITS hashes and pixel photometry verified.' if cache else 'Supply a cache for optional pixel verification.')


if __name__=='__main__':
    main(Path(sys.argv[1]) if len(sys.argv)>1 else None)
