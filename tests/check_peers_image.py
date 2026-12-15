"""Offline independent template, exposure, and injection checks; optional FITS archive."""
from collections import Counter, defaultdict
import csv
from pathlib import Path
import sys
from hashlib import sha256
import gzip
from io import BytesIO
from math import hypot,cos,radians
import numpy as np

DATA=Path(__file__).resolve().parents[1]/'data'
IDS=('1716222','25819')


def read(name):
    with (DATA/('peers-'+name+'.csv')).open() as f:
        return list(csv.DictReader(f))


def near(a,b):
    np.testing.assert_allclose(a,b,atol=2e-8,rtol=2e-10)


def verify_frames(cache):
    rows=read('image-frames')
    assert len(rows)==len(set(r['file'] for r in rows))==344
    assert Counter(r['archive'] for r in rows)=={'ibe':322,'s3':22}
    assert Counter(r['status'] for r in rows)=={'ok':318,'edge':22,'masked':3,'star-shift':1}
    if cache:
        from astropy.io import fits
        for s in read('image-controls'):
            blob=(cache/('field'+s['id']+'.fits')).read_bytes()
            assert sha256(blob).hexdigest()==s['sha256']
            cat=fits.getdata(BytesIO(blob))
            ref,=cat[cat['ls_id_dr11']==int(s['ls_id'])]
            assert ref['type']=='PSF'
            for k in ('ra','dec','ref_epoch','pmra','pmdec','flux_w1','flux_w2'):
                near(ref[k],float(s[k]))
        for r in rows:
            blob=(cache/r['archive']/(r['file'] if r['archive']=='ibe' else r['file'][:-3])).read_bytes()
            if blob[:2]==b'\x1f\x8b':
                blob=gzip.decompress(blob)
            assert sha256(blob).hexdigest()==r['sha256']
            h=fits.getheader(BytesIO(blob))
            assert int(h['BAND'])==int(r['band'][-1])
            near(h['MJD_OBS'],float(r['mjd']))
            near(h['MAGZP'],float(r['magzp']))
    meta=read('signed-meta')
    selected=set()
    for i in IDS:
        bydate=defaultdict(list)
        for q in meta:
            if q['id']==i:
                bydate[float(q['mjd_obs'])].append(q)
        dates=sorted(t for t,m in bydate.items() if {v['band'] for v in m}=={'1','2'})
        visits=np.split(dates,np.where(np.diff(dates)>30)[0]+1)
        assert len(visits)==22
        for index,visit in enumerate(visits,1):
            if min(visit)<=58854 and max(visit)>=58840:
                continue
            for k in range(4):
                for q in bydate[visit[int((k+.5)*len(visit)/4)]]:
                    selected.add((i,index,'W'+q['band'],q['scan_id'],q['frame_num']))
    assert selected=={(r['id'],int(r['visit']),r['band'],r['scan'],r['frame']) for r in rows}


def check_band(i,b):
    def group(name):
        return [r for r in read('image'+name) if r['id']==i and r['band']==b]
    result,=group('')
    frame=[v for v in group('-frames') if v['status']=='ok']
    assert len(frame)==int(result['nframe'])
    leave=group('-omit')
    assert len(leave)==len({r['visit'] for r in frame})==int(result['nvisit'])
    assert sum(int(r['n']) for r in leave)==len(frame)
    near(float(result['low']),min(float(v['center']) for v in leave))
    near(float(result['high']),max(float(v['center']) for v in leave))
    grid=group('-grid')
    star=group('-psf')
    def arr(rows,key):
        return np.array([float(v[key]) for v in rows])
    assert len(grid)==625 and len(star)==1681
    x,y=arr(grid,'x'),arr(grid,'y')
    assert len(set(zip(x,y)))==625
    radius=np.hypot(x,y)
    target=arr(grid,'diff')
    near(arr(grid,'after')-arr(grid,'before'),target)
    function={}
    for k in ('before','after'):
        sf=np.zeros((41,41))
        for row in star:
            sf[int(row['y'])+20,int(row['x'])+20]=float(row['psf_'+k])
        near(sf[y.astype(int)+20,x.astype(int)+20],arr(grid,'psf_'+k))
        near(arr(grid,'psf_'+k)[radius<=10].sum(),1)
        near(arr(grid,k)[radius<=10].sum(),float(result['aperture_'+k]))
        function[k]=sf
    P=(function['before']+function['after'])/2
    def move(psf,dx,dy):
        # Grid points are integers; for a translation the same bilinear
        # coefficients apply at every retained sky point.
        s,t=int(np.floor(dx)),int(np.floor(dy))
        xp,yp=x.astype(int)-s+20,y.astype(int)-t+20
        a=dx-s
        c=dy-t
        xx=np.clip(xp,1,40)
        yy=np.clip(yp,1,40)
        return ((1-a)*((1-c)*psf[yy,xx]+c*psf[yy-1,xx])
                  +a*((1-c)*psf[yy,xx-1]+c*psf[yy-1,xx-1]))
    def fit(psf,p,values,r=10):
        use=radius<=r
        Z=np.column_stack([np.ones(625),x,y]+[move(psf,*d) for d in p])[use]
        f=values[use]
        c=np.linalg.solve(Z.T@Z,Z.T@f)
        resid=f-Z@c
        return c[3:],resid@resid
    neighbors=[r for r in read('image-neighbors') if r['id']==i]
    pos=[(float(r['dx']),float(r['dy'])) for r in neighbors]
    main=[q for q in pos if hypot(*q)<=6]
    a,rss=fit(P,main,target)
    near(float(result['rss_all']),rss)
    near(float(result['center']),a[0])
    near(float(result['rss_no_center']),fit(P,main[1:],target)[1])
    near(float(result['rss_plane']),fit(P,[],target)[1])
    near(float(result['extended']),fit(P,pos,target)[0][0])
    for r in (8,12):
        near(float(result['rad'+str(r)]),fit(P,main,target,r)[0][0])
    for v in group('-fit'):
        k=int(v['k'])
        near(a[k],float(v['delta']))
        t,z=fit(P,[main[k]],target)
        near(t[0],float(v['single']))
        near(z,float(v['rss']))
        for name,label in [('early','before'),('late','after')]:
            near(float(v[name]),fit(function[label],main,arr(grid,label))[0][k])
    q=(float(result['peak_x']),float(result['peak_y']))
    near(float(result['rss_best']),fit(P,[q],target)[1])
    p=main if i==IDS[0] else pos
    base,_=fit(P,p,target)
    rows=group('-inject')
    assert len(rows)==28
    allscenes=[]
    for v in rows:
        at=(float(v['dx']),float(v['dy']))
        j=next(j for j,t in enumerate(neighbors) if j and float(t['w1'])==max(float(u['w1']) for u in neighbors[1:len(p)]))
        assert at==p[0 if v['at']=='center' else j]
        shape=P if v['shape']=='same' else function['after']
        A=float(v['added'])
        obs=target+A*move(shape,*at)
        allscenes.append(obs[radius<=10])
        delta=fit(P,p,obs)[0]-base
        near([float(v['center']),float(v['neighbor'])],delta[[0,j]])
        if v['shape']=='same':
            near(delta[[0,j]],[A,0] if v['at']=='center' else [0,A])
    # Independent evaluation of all positive point-template peaks by offsets
    # on the 0.25 arcsec grid, using a QR projection of the linear sky.
    z=np.arange(-9,9.01,.25)
    offsets=np.array([(dx,dy) for dy in z for dx in z])
    m=radius<=10
    sky=np.column_stack((x[m],y[m],np.ones(m.sum())))
    Q,_=np.linalg.qr(sky)
    T=np.stack([move(P,*d)[m] for d in offsets])
    T-=T@Q@Q.T
    T/=np.linalg.norm(T,axis=1)[:,None]
    cr=T@np.stack(allscenes).T
    assert np.all(cr.max(axis=0)>0)
    peaks=offsets[cr.argmax(axis=0)]
    near(peaks,np.stack([arr(rows,'peak_x'),arr(rows,'peak_y')],axis=1))
    small=np.all(abs(offsets)<=6,axis=1)
    near(offsets[small][cr[small,0].argmax()],q)


if __name__=='__main__':
    verify_frames(Path(sys.argv[1]) if len(sys.argv)>1 else None)
    for i in IDS:
        for b in ('W1','W2'):
            check_band(i,b)
    print('OK: 344 exposures, 318 retained, 4 difference maps and 112 injections.')
