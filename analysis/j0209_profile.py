"""Forced measurements using a local empirical template. No source finding.
Read cached ZTF science cutouts as described in notes/j0209-profile.md.
"""
import csv
from hashlib import sha256
from pathlib import Path
import sys
import numpy as np
from j0209_selection import choose, metadata, COORDS, PS1, DATA


def save(suffix,rows):
    with (DATA/('j0209-profile'+suffix+'.csv')).open('w',newline='') as f:
        out=csv.DictWriter(f,list(rows[0]),lineterminator='\n')
        out.writeheader()
        out.writerows(rows)


def blanks():
    with (DATA/'j0209-profile-mask.csv').open() as f:
        sky=np.array([[float(row['ra']),float(row['dec'])] for row in csv.DictReader(f)])
    x,y=COORDS[0]
    step=1/(3600*np.cos(np.deg2rad(y)))
    sites=[]
    for j in range(-72,73,12):
        for i in range(-72,73,12):
            c=(x+step*i,y+j/3600)
            d=np.linalg.norm((sky-c)*[1/step,3600],axis=1)
            if d.min()>10 and np.hypot(i,j)>10 and np.hypot(i-39,j-54)>19:
                sites.append(c)
    return sites


def shifted(x):
    a=np.sinc(x)*np.sinc(x/4)*(abs(x)<4)
    return a/a.sum(axis=1,keepdims=True)


def fit(im,star,where,radius=5):
    # Resample only the bright reference stamp. Never move the target data.
    x,y=where
    u,v=star
    p=np.arange(-radius,radius+1)+round(x)
    q=np.arange(-radius,radius+1)+round(y)
    s=np.arange(-radius-5,radius+6)+round(u)
    t=np.arange(-radius-5,radius+6)+round(v)
    W=shifted((p-x+u)[:,None]-s)
    H=shifted((q-y+v)[:,None]-t)
    template=H@im[np.ix_(t,s)]@W.T
    dx,dy=np.meshgrid(p-x,q-y)
    active=dx**2+dy**2<=radius**2
    X=np.stack([np.ones(active.sum()),dx[active],dy[active]],axis=1)
    a=template[active]
    c=a-X@np.linalg.lstsq(X,a,rcond=None)[0]
    w=c/(c@c)
    assert abs(w@a-1)<1.e-9 and max(abs(w@X))<1.e-12
    return w@im[np.ix_(q,p)][active]


def scale(band,idx,color):
    g,r=PS1['g'],PS1['r']
    return 3631000*10**(-.4*(PS1[band][1]+color*((g[idx]-r[idx])-(g[1]-r[1]))))


def extract(cache):
    from astropy.io import fits
    from astropy.wcs import WCS
    sites=blanks()
    coords=list(COORDS)+sites
    details=[]
    stamps=[]
    for r in choose(metadata(cache/'images.tbl')):
        d=r['filefracday']
        path=cache/(d+'.fits')
        im,h=fits.getdata(path,header=True)
        im=im.astype(float)
        assert str(h['EXPID'])==r['expid']
        b=r['filtercode'][1]
        xy=WCS(h).all_world2pix(coords,0)
        assert np.min(xy)>8 and np.min(np.array(im.shape)[::-1]-xy)>8
        gain=scale(b,0,h['CLRCOEFF'])
        def target(rad):
            return gain*fit(im,xy[1],xy[0],rad)
        check=scale(b,2,h['CLRCOEFF'])*fit(im,xy[1],xy[2])
        a=np.array([gain*fit(im,xy[1],c) for c in xy[3:]])
        assert np.all(np.isfinite(a))
        for j,(ra,dec) in enumerate(sites):
            stamps.append(dict(expid=r['expid'],site=j,ra=ra,dec=dec,flux=a[j]))
        bg=np.median(a)
        err=1.482602218505602*np.median(abs(a-bg))
        details.append(dict(year=int(d[:4]),band=b,expid=r['expid'],filefracday=d,
            mjd=float(h['OBSMJD'])+15/86400,flux=target(5),err=err,sky=bg,
            ref=check,r4=target(4),r6=target(6),n=len(a),seeing=h['SEEING'],
            sha256=sha256(path.read_bytes()).hexdigest()))
    assert len(details)==140
    save('',details)
    save('-sky',stamps)
    print(len(sites),'sky positions per frame')


def summaries():
    with (DATA/'j0209-profile.csv').open() as f:
        frames=list(csv.DictReader(f))
    with (DATA/'j0209-selection.csv').open() as f:
        det={q['expid']:int(q['detected']) for q in csv.DictReader(f)}
    with (DATA/'j0209-profile-sky.csv').open() as f:
        sky={}
        for r in csv.DictReader(f):
            sky.setdefault(r['expid'],[]).append(float(r['flux']))
    rows=[]
    pairs=[]
    for band in 'gr':
        group=[q for q in frames if q['band']==band]
        x=np.array([[float(q[k]) for q in group] for k in ('flux','err','sky','ref','r4','r6','mjd')])
        flux,err,bg,ref,r4,r6,t=x
        hit=np.array([bool(det[q['expid']]) for q in group])
        ctl=np.array([sky[q['expid']] for q in group])
        for year in range(2018,2025):
            use=np.array([int(q['year'])==year for q in group])
            z=flux[use]
            rows.append(dict(year=year,band=band,n=len(z),hits=hit[use].sum(),flux=z.mean(),
                 err=z.std(ddof=1)/np.sqrt(len(z)),noise=np.linalg.norm(err[use])/len(z),
                 median=np.median(z),sub=(z-bg[use]).mean(),ref=ref[use].mean(),
                 r4=r4[use].mean(),r6=r6[use].mean(),sky=bg[use].mean()))
        late=t>58847
        assert late.sum()==50
        sky_delta=ctl[late].mean(axis=0)-ctl[~late].mean(axis=0)
        for key,arr in [('all',flux),('hit',flux),('sub',flux-bg),('ref',ref),('r4',r4),('r6',r6)]:
            usable=hit if key=='hit' else np.ones(len(hit),bool)
            first=arr[usable&~late]
            last=arr[usable&late]
            delta=last.mean()-first.mean()
            pairs.append(dict(band=band,mode=key,n0=len(first),n1=len(last),
                first=first.mean(),last=last.mean(),delta=delta,change=delta/first.mean(),
                scatter=np.sqrt(first.var(ddof=1)/len(first)+last.var(ddof=1)/len(last)),
                blankstd=sky_delta.std(ddof=1) if key=='all' else '',
                larger=sum(abs(sky_delta)>=abs(delta)) if key=='all' else ''))
            print(band,key,len(first),len(last),'change %.2f%%'%(100*delta/first.mean()),'difference %.6f'%delta)
    save('-years',rows)
    save('-change',pairs)


if __name__=='__main__':
    if len(sys.argv)>1:
        extract(Path(sys.argv[1]))
    summaries()
