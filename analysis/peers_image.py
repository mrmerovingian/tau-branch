"""Test whether the sky location of the excess agrees with the optical position."""
from collections import defaultdict,Counter
from concurrent.futures import ThreadPoolExecutor
from csv import DictReader,DictWriter
from hashlib import sha256
from pathlib import Path
from time import sleep
from urllib.parse import urlparse
import gzip
import http.client
import threading
import subprocess

DATA=Path(__file__).resolve().parents[1]/'data'
IDS=('1716222','25819')
ORIGIN='https://irsa.ipac.caltech.edu/ibe/data/wise/neowiser/p1bm_frm'
SIZE=.12


def read(name):
    with (DATA/('peers-'+name+'.csv')).open() as f:
        return list(DictReader(f))


def write(name,rows):
    with (DATA/('peers-image'+name+'.csv')).open('w',newline='') as f:
        w=DictWriter(f,list(rows[0]),lineterminator='\n')
        w.writeheader()
        w.writerows(rows)


def choose():
    sources={r['id']:r for r in read('forced-sources') if r['k']=='0'}
    allrows=read('signed-meta')
    jobs=[]
    for i in IDS:
        centre=sources[i]
        ra,dec=(float(centre[k]) for k in ('ra','dec'))
        frames=defaultdict(dict)
        for r in allrows:
            if r['id']==i:
                frames[r['scan_id'],r['frame_num']][r['band']]=r
        both=sorted((float(pair['1']['mjd_obs']),s,n) for (s,n),pair in frames.items()
                    if len(pair)==2)
        visits=[]
        for t,s,n in both:
            if not visits or t-visits[-1][-1][0]>30:
                visits.append([])
            visits[-1].append((t,s,n))
        assert len(visits)==22
        for e,points in enumerate(visits,1):
            if not (points[-1][0]<58840 or points[0][0]>58854):
                continue
            assert len(points)>=4
            for k in range(4):
                t,s,n=points[(2*k+1)*len(points)//8]
                for b in ('1','2'):
                    file=s+str(n).zfill(3)+'-w'+b+'-int-1b.fits'
                    url=(f'{ORIGIN}/{s[-2:]}/{s}/{int(n):03d}/{file}'
                         f'?center={ra:.7f},{dec:.7f}&size={SIZE}')
                    jobs.append(dict(id=i,visit=e,late=int(t>58847),quartile=k,band='W'+b,
                                 scan=s,frame=n,mjd=t,magzp=frames[s,n][b]['magzp'],
                                 file=file+'.gz',url=url))
    return sorted(jobs,key=lambda x:([1,3,0,2].index(x['quartile']),x['visit'],x['id'],x['band']))


def remote(job):
    return job['url'].split('?')[0].replace(ORIGIN,
        'https://nasa-irsa-wise.s3.us-west-2.amazonaws.com/wise/neowiser/images/p1bm_frm')


def fallback(folder,jobs):
    store=folder/'s3'
    store.mkdir(exist_ok=True,parents=True)
    for job in jobs:
        path=store/job['file'][:-3]
        if path.exists() or (folder/'ibe'/job['file']).exists():
            continue
        raw=subprocess.check_output(['curl','-fsSL','--retry','1','--max-time','55',remote(job)])
        assert raw.startswith(b'SIMPLE  =') and len(raw)%2880==0
        path.write_bytes(raw)
        print('S3',path.name,flush=True)
        sleep(1)


def fetch(folder):
    folder.mkdir(exist_ok=True,parents=True)
    for i in IDS:
        file=folder/('field'+i+'.fits')
        if not file.exists():
            raw=subprocess.check_output(['curl','-fsSL','--max-time','60',fieldurl(i)])
            assert raw.startswith(b'SIMPLE  =')
            file.write_bytes(raw)
    cache=folder/'ibe'
    cache.mkdir(exist_ok=True,parents=True)
    local=threading.local()
    def get(job):
        path=cache/job['file']
        if path.exists():
            return True
        url=urlparse(job['url'])
        for attempt in range(2):
            try:
                if getattr(local,'conn',None) is None:
                    local.conn=http.client.HTTPSConnection(url.netloc,timeout=40)
                local.conn.request('GET',url.path+'?'+url.query)
                rep=local.conn.getresponse()
                raw=rep.read()
                if rep.status!=200:
                    raise OSError('HTTP '+str(rep.status))
                f=gzip.decompress(raw) if raw.startswith(b'\x1f\x8b') else raw
                if len(f)%2880 or not f.startswith(b'SIMPLE  ='):
                    raise OSError('invalid FITS')
                path.write_bytes(raw)
                sleep(.6)
                return True
            except (OSError,http.client.HTTPException,EOFError) as err:
                if getattr(local,'conn',None) is not None:
                    local.conn.close()
                    local.conn=None
                print('Attempt',attempt+1,path.name,str(err)[:125],flush=True)
                sleep(2+attempt)
        return False
    manifest=DATA/'peers-image-frames.csv'
    s3={r['file'] for r in read('image-frames') if r['archive']=='s3'} if manifest.exists() else set()
    jobs=[j for j in choose() if j['file'] not in s3]
    missing=[]
    with ThreadPoolExecutor(max_workers=2) as pool:
        for k,ok in enumerate(pool.map(get,jobs),1):
            if not ok:
                missing.append(jobs[k-1]['file'])
            if k%20==0:
                print('Checked',k,'of',len(jobs),flush=True)
    print('Downloaded',len(jobs)-len(missing),'missing',missing,flush=True)
    fallback(folder,choose())

import numpy as np
from math import cos,radians,hypot
from io import BytesIO
import warnings
from argparse import ArgumentParser

Y,X=np.mgrid[-20:21,-20:21].astype(float)
R=np.hypot(X,Y)
SMALL=np.s_[8:33,8:33]
FIT=R[SMALL]<=10.
AP=R<=10.
targets={r['id']:r for r in read('forced-sources') if r['id'] in IDS and r['k']=='0'}


def fieldurl(i):
    ra,dec=(float(targets[i][k]) for k in ('ra','dec'))
    return ('https://www.legacysurvey.org/viewer/ls-dr11/cat.fits'
            f'?ralo={ra-.045:.7f}&rahi={ra+.045:.7f}&declo={dec-.045:.7f}&dechi={dec+.045:.7f}')


def angle(ra,dec,centre):
    return ((ra-float(centre['ra']))*3600*cos(radians(float(centre['dec']))),
            (dec-float(centre['dec']))*3600)


def references(folder):
    from astropy.io import fits
    stars={}
    for i in IDS:
        path=folder/('field'+i+'.fits')
        tab=fits.getdata(path)
        dist=np.hypot(*angle(tab['ra'],tab['dec'],targets[i]))
        good=tab[(dist>=30)&(dist<120)&(tab['type']=='PSF')&(tab['ref_cat']=='G3')&
                 (tab['fracflux_w1']<.05)&(tab['fracflux_w2']<.05)&
                 (tab['wisemask_w1']==0)&(tab['wisemask_w2']==0)&tab['brick_primary']]
        r=max(good,key=lambda row:row['flux_w1'])
        stars[i]=dict(id=i,ls_id=str(r['ls_id_dr11']),dist=float(hypot(*angle(r['ra'],r['dec'],targets[i]))),
                      **{k:float(r[k]) for k in ['ra','dec','ref_epoch','pmra','pmdec','flux_w1','flux_w2']},
                      sha256=sha256(path.read_bytes()).hexdigest())
    return stars


def interp(image,x,y):
    """Bilinear interpolation. Return numerator and surviving footprint fraction."""
    ix,iy=np.floor(x).astype(int),np.floor(y).astype(int)
    a,b=x-ix,y-iy
    den=np.zeros_like(a)
    num=np.zeros_like(a)
    for i,j,w in ((ix,iy,(1-a)*(1-b)),(ix+1,iy,a*(1-b)),
                  (ix,iy+1,(1-a)*b),(ix+1,iy+1,a*b)):
        vals=image[np.clip(j,0,image.shape[0]-1),np.clip(i,0,image.shape[1]-1)]
        valid=np.isfinite(vals)&(i>=0)&(i<image.shape[1])&(j>=0)&(j<image.shape[0])
        den+=np.where(valid,w,0.)
        num+=np.where(valid,w*vals,0.)
    return num,den


def starcentre(image,px,py):
    """A positive reference star only. Gaussian used for registration, not the science PSF."""
    y,x=np.mgrid[-6:7,-6:7]
    x+=round(px)
    y+=round(py)
    v=image[y,x]
    use=np.isfinite(v)
    if use.sum()<110:
        raise ValueError('star-mask')
    xx,yy=x[use]-px,y[use]-py
    v=v[use]
    dx=dy=0.
    for _ in range(6):
        g=np.exp(-.5*((xx-dx)**2+(yy-dy)**2)/1.05**2)
        design=np.column_stack((g,(xx-dx)*g/1.05**2,(yy-dy)*g/1.05**2,
                                np.ones_like(g),xx,yy))
        amp,u,w=np.linalg.lstsq(design,v,rcond=None)[0][:3]
        if amp<=0:
            raise ValueError('star-peak')
        dx+=u/amp
        dy+=w/amp
        if hypot(dx,dy)>.8:
            raise ValueError('star-shift')
    return dx,dy


def extract_one(path,job,star):
    from astropy.io import fits
    from astropy.wcs import WCS,FITSFixedWarning
    raw=path.read_bytes()
    raw=gzip.decompress(raw) if raw.startswith(b'\x1f\x8b') else raw
    data,h=fits.getdata(BytesIO(raw),header=True)
    with warnings.catch_warnings():
        warnings.simplefilter('ignore',FITSFixedWarning)
        w=WCS(h)
    assert abs(h['MJD_OBS']-job['mjd'])<1e-6 and abs(h['MAGZP']-float(job['magzp']))<1e-4
    assert int(h['BAND'])==int(job['band'][1])
    meta=dict(job,sha256=sha256(raw).hexdigest(),status='',dx='',dy='',star_dn='')
    target=targets[job['id']]
    years=(job['mjd']-51544.5)/365.25+2000-star['ref_epoch']
    ra=star['ra']+years*star['pmra']/3600000/cos(radians(star['dec']))
    dec=star['dec']+years*star['pmdec']/3600000
    centres=[(float(target['ra']),float(target['dec'])),(ra,dec)]
    native=w.all_world2pix(centres,0)
    if not all(10<=u<=data.shape[1]-11 and 10<=v<=data.shape[0]-11 for u,v in native):
        return dict(meta,status='edge'),None
    try:
        dx,dy=starcentre(data,*native[1])
    except ValueError as why:
        return dict(meta,status=str(why)),None
    meta.update(dx=dx,dy=dy)
    maps=[]
    for (a,d),(u,v) in zip(centres,native):
        xx,yy=w.all_world2pix(a+X/(3600*cos(radians(d))),d+Y/3600,0)
        ix,iy=round(u),round(v)
        by,bx=np.mgrid[iy-9:iy+10,ix-9:ix+10]
        bdist=np.hypot(bx-u-dx,by-v-dy)
        values=data[by,bx][(bdist>=6)&(bdist<=9)]
        if np.isfinite(values).sum()<70:
            return dict(meta,status='background'),None
        sky=np.nanmedian(values)
        num,den=interp(data-sky,xx+dx,yy+dy)
        if np.mean(den[R<=6])<.80:
            return dict(meta,status='masked'),None
        maps.append([num,den])
    sm,wt=maps[1]
    star_area=sm[AP].sum()*AP.sum()/wt[AP].sum()
    if not star_area>0:
        return dict(meta,status='star-flux'),None
    meta.update(status='ok',star_dn=star_area)
    return meta,np.asarray(maps)


def extract(folder,jobs):
    star=references(folder)
    raw=[]
    maps={}
    for job in jobs:
        path=folder/'ibe'/job['file']
        is_ibe=path.exists()
        if not is_ibe:
            path=folder/'s3'/job['file'][:-3]
        meta,m=extract_one(path,job,star[job['id']])
        meta['archive']='ibe' if is_ibe else 's3'
        if not is_ibe:
            meta['url']=remote(job)
        raw.append(meta)
        if m is not None:
            maps[job['file']]=m
    return star,raw,maps


def make_stacks(i,b,frames,maps,ref):
    """One entry per frame. All groups fixed by visit time and parity."""
    out=defaultdict(list)
    off={'W1':2.699,'W2':3.339}[b]
    for r in frames:
        if r['id']!=i or r['band']!=b or r['status']!='ok':
            continue
        m=maps[r['file']].copy()
        m[:,0]*=3.631e9*10**(-.4*(float(r['magzp'])+off))/(2.75**2)
        out[r['late'],r['visit']%2].append((r['visit'],m))
    return out


def stack(lst,scale,omit=None):
    a=np.stack([v for e,v in lst if e!=omit])
    f=a[:,:,0]
    w=a[:,:,1]
    # One robust rejection pass. Avoid exploding small footprint corrections.
    q=np.where(w>=.5,f/np.maximum(w,1.e-6),np.nan)
    with warnings.catch_warnings():
        warnings.filterwarnings('ignore',message='All-NaN slice encountered')
        cen=np.nanmedian(q,axis=0)
        resid=np.abs(q-cen)
        mad=np.nanmedian(resid,axis=0)
    ok=np.isfinite(q)&(resid<=np.maximum(5*1.4826*mad,1.e-8))
    den=np.where(ok,w,0).sum(axis=0)
    assert np.all(den[:,R<=18]>0)
    im=np.where(ok,f,0).sum(axis=0)/np.maximum(den,.01)
    total=im[1,AP].sum()
    assert total>0
    return np.stack([im[0]*scale/total, im[1]/total, im[0],im[1]])


def combine(stacks,scale,omit=None):
    return {k:stack(v,scale,omit) for k,v in stacks.items()}


def fields(group,season=None):
    def average(t):
        return np.mean([v for (e,s),v in group.items() if e==t and (season is None or season==s)],axis=0)
    a=average(0)
    b=average(1)
    return a,b,(a[1]+b[1])/2


def sphere(templ,dx,dy):
    return interp(templ,X[SMALL]+20-dx,Y[SMALL]+20-dy)[0]


def centres(i):
    return [angle(float(r['ra']),float(r['dec']),targets[i]) for r in read('forced-sources') if r['id']==i]


def models(i,templ,delta,radius,positions=None):
    use=R[SMALL]<=radius
    x,y=X[SMALL][use],Y[SMALL][use]
    plane=np.column_stack([np.ones_like(x),x,y])
    data=delta[use]
    def regression(A):
        p=np.linalg.lstsq(A,data,rcond=None)[0]
        return p,np.sum((data-A@p)**2)
    point=centres(i) if positions is None else positions
    maps=[sphere(templ,u,v)[use] for u,v in point]
    joint=np.column_stack([*maps,plane])
    p,e=regression(joint)
    responses=[]
    for q in maps:
        coef,rss=regression(np.column_stack([q,plane]))
        responses.append((coef[0],rss))
    _,rss0=regression(plane)
    _,rssN=regression(np.column_stack([*maps[1:],plane]))
    return p[:len(point)],responses,e,rssN,rss0


def search_grid(templ,limit):
    # Grid of trial positions, excluding nonpositive fitted excesses.
    ix,iy=X[SMALL][FIT],Y[SMALL][FIT]
    H=np.column_stack((np.ones_like(ix),ix,iy))
    L=np.linalg.pinv(H)
    yy,xx=np.mgrid[-limit:limit+.1:.25,-limit:limit+.1:.25]
    q=interp(templ,ix+20-xx.ravel()[:,None],iy+20-yy.ravel()[:,None])[0]
    q-=((q@H)@L)
    return xx.ravel(),yy.ravel(),q/np.sqrt(np.sum(q*q,axis=1))[:,None]


def peak(templ,delta):
    xx,yy,v=search_grid(templ,6)
    score=np.maximum(v@delta[FIT],0.)
    k=np.argmax(score)
    return float(xx[k]),float(yy[k]),float(score[k]**2)


def diagnostics(i,b,m):
    a,c,psf=fields(m)
    delta=(c[0]-a[0])[SMALL]
    p,sol,rss,rssn,r0=models(i,psf,delta,10)
    peak_x,peak_y,gain=peak(psf,delta)
    core=models(i,psf,(c[2]-a[2])[SMALL],10)[0][0]
    control=[models(i,psf,delta,r)[0][0] for r in (8,12)]
    season=[]
    for j in (0,1):
        u,v,P=fields(m,j)
        season.append(models(i,P,(v[0]-u[0])[SMALL],10)[0][0])
    native=[sum(v[3][AP]) for v in (a,c)]
    return dict(id=i,band=b,peak_x=peak_x,peak_y=peak_y,center=p[0],
                aperture_before=a[0][AP].sum(),aperture_after=c[0][AP].sum(),
                flux_control=core,star_ratio=native[1]/native[0],rad8=control[0],rad12=control[1],
                even=season[0],odd=season[1],rss_all=rss,rss_no_center=rssn,
                rss_plane=r0,rss_best=r0-gain),p,sol


def nearby(folder):
    from astropy.io import fits
    rows=[]
    for i in IDS:
        tab=fits.getdata(folder/('field'+i+'.fits'))
        x,y=angle(tab['ra'],tab['dec'],targets[i])
        d=np.hypot(x,y)
        for j in np.argsort(d):
            r=tab[j]
            if d[j]<=9 and r['brick_primary'] and r['type']!='DUP':
                rows.append(dict(id=i,ls_id=str(r['ls_id_dr11']),dx=x[j],dy=y[j],dist=d[j],type=r['type'],w1=float(r['flux_w1'])*3.631))
        assert sum(r['id']==i and r['dist']<=6 for r in rows)==len(centres(i))
    return rows


def detailed(folder):
    ref,frames,maps=extract(folder,choose())
    near=nearby(folder)
    print('Frames',len(frames),Counter(x['status'] for x in frames))
    grid=[]
    templates=[]
    results=[]
    sourcefit=[]
    influence=[]
    injections=[]
    for i in IDS:
        for b in ('W1','W2'):
            samples=make_stacks(i,b,frames,maps,ref[i])
            scale=ref[i]['flux_'+b.lower()]*3.631
            g=combine(samples,scale)
            a,c,psf=fields(g)
            for iy in range(41):
                for ix in range(41):
                    x,y=ix-20,iy-20
                    row=dict(id=i,band=b,x=x,y=y)
                    templates.append(dict(row,psf_before=a[1,iy,ix],psf_after=c[1,iy,ix]))
                    if max(abs(x),abs(y))<=12:
                        grid.append(dict(row,before=a[0,iy,ix],after=c[0,iy,ix],
                                 diff=c[0,iy,ix]-a[0,iy,ix],
                                 psf_before=a[1,iy,ix],psf_after=c[1,iy,ix]))
            injections.extend(inject(i,b,near,psf,c[1],(c[0]-a[0])[SMALL]))
            pos9=[(r['dx'],r['dy']) for r in near if r['id']==i]
            obs,p,sol=diagnostics(i,b,g)
            obs['extended']=models(i,psf,(c[0]-a[0])[SMALL],10,pos9)[0][0]
            early=models(i,a[1],a[0][SMALL],10)[0]
            late=models(i,c[1],c[0][SMALL],10)[0]
            obs['separate']=late[0]-early[0]
            members=centres(i)
            for k,((dx,dy),inc,(alone,rss)) in enumerate(zip(members,p,sol)):
                sourcefit.append(dict(id=i,band=b,k=k,x=dx,y=dy,delta=inc,single=alone,
                                      rss=rss,early=early[k],late=late[k],separate=late[k]-early[k]))
            vectors=[]
            for key in sorted(samples):
                visits=sorted(set(e for e,_ in samples[key]))
                for e in visits:
                    q=dict(g)
                    q[key]=stack(samples[key],scale,e)
                    u,v,P=fields(q)
                    estimate=models(i,P,(v[0]-u[0])[SMALL],10)[0]
                    vectors.append(estimate)
                    influence.append(dict(id=i,band=b,visit=e,late=key[0],parity=key[1],
                        n=sum(j==e for j,_ in samples[key]),center=estimate[0],
                        separate=models(i,v[1],v[0][SMALL],10)[0][0]-models(i,u[1],u[0][SMALL],10)[0][0]))
            obs['nframe']=sum(map(len,samples.values()))
            obs['nvisit']=len(vectors)
            for j,key in enumerate(('low','high')):
                obs[key]=(np.min,np.max)[j](np.asarray(vectors)[:,0])
            for z in range(1,len(members)+1):
                sourcefit[-z]['low']=np.min(np.asarray(vectors)[:,-z])
                sourcefit[-z]['high']=np.max(np.asarray(vectors)[:,-z])
            print(i,b,{k:round(float(x),4) for k,x in obs.items() if k not in ('id','band')})
            results.append(obs)
    write('-inject',injections)
    write('-grid',grid)
    write('-psf',templates)
    write('-controls',list(ref.values()))
    write('-neighbors',near)
    write('-frames',frames)
    write('-fit',sourcefit)
    write('-omit',influence)
    write('',results)


def inject(i,b,near,psf,late,delta):
    # Same positions as the principal fit where a close neighbor exists.
    radius=6 if i==IDS[0] else 9
    comps=[r for r in near if r['id']==i and r['dist']<=radius]
    pos=[(r['dx'],r['dy']) for r in comps]
    j=max(range(1,len(pos)),key=lambda k:comps[k]['w1'])
    original=models(i,psf,delta,10,pos)[0]
    out=[]
    scenes=[]
    for place,index in (('center',0),('neighbor',j)):
        x,y=pos[index]
        for label,image in (('same',psf),('late',late)):
            template=sphere(image,x,y)
            for amp in range(0,301,50):
                obs=delta+amp*template
                coef=models(i,psf,obs,10,pos)[0]-original
                out.append(dict(id=i,band=b,at=place,shape=label,added=amp,dx=x,dy=y,
                                center=coef[0],neighbor=coef[j]))
                scenes.append(obs[FIT])
    xx,yy,basis=search_grid(psf,9)
    peaks=np.argmax(np.maximum(basis@np.asarray(scenes).T,0.),axis=0)
    for r,k in zip(out,peaks):
        r.update(peak_x=xx[k],peak_y=yy[k])
    return out


def replay():
    images=read('image-grid')
    stars=read('image-psf')
    near=[dict(id=r['id'],**{k:float(r[k]) for k in ('dx','dy','dist','w1')})
          for r in read('image-neighbors')]
    results=[]
    for i in IDS:
        for b in ('W1','W2'):
            def asmap(lst,key,n):
                return np.asarray([float(r[key]) for r in lst if r['id']==i and r['band']==b]).reshape(n,n)
            before=asmap(stars,'psf_before',41)
            after=asmap(stars,'psf_after',41)
            p=(before+after)/2
            d=asmap(images,'after',25)-asmap(images,'before',25)
            coef=models(i,p,d,10)[0]
            x,y,_=peak(p,d)
            print(i,b,'position',x,y,'joint fit',coef)
            results.extend(inject(i,b,near,p,after,d))
    write('-inject',results)


if __name__=='__main__':
    parser=ArgumentParser(description=__doc__)
    modes=parser.add_mutually_exclusive_group()
    modes.add_argument('--fetch',type=Path)
    modes.add_argument('--cache',type=Path)
    args=parser.parse_args()
    if args.fetch:
        fetch(args.fetch)
    if args.fetch or args.cache:
        detailed(args.fetch or args.cache)
    else:
        replay()
