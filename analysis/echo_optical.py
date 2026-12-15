"""Six Mandal et al. (2024, CC BY 4.0) optical curves and an independent ICCF audit."""
import argparse
import csv
from hashlib import sha256
from io import BytesIO
from pathlib import Path
import tarfile

import numpy as np

DATA = Path(__file__).resolve().parents[1]/'data'
URL = 'https://content.cld.iop.org/journals/0004-637X/968/2/59/revision1/apjad414dt3_mrt.tar.gz'
CHECK = '199506e5a9016d76112ac98b71950701e52833427f5d0812828e38cd15cc75f1'
IDS = ['2578827','1561676','1716222','36047','1413956','1666630']
CASES = ('base','matched','year','half')
MINIMUM = 6


def write(suffix, rows):
    with (DATA/('echo-optical'+suffix+'.csv')).open('w',newline='') as f:
        out = csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n')
        out.writeheader()
        for row in rows:
            out.writerow({k: (format(x,'.12g') if np.isfinite(x) else '')
                          if isinstance(x,(float,np.floating)) else x for k,x in row.items()})


def read(name):
    with (DATA/(name+'.csv')).open(encoding='utf-8') as f:
        return list(csv.DictReader(f))


def extract(source):
    if source=='--fetch':
        from urllib.request import urlopen
        with urlopen(URL,timeout=90) as stream:
            raw=stream.read()
    else:
        raw=Path(source).read_bytes()
    if sha256(raw).hexdigest()!=CHECK:
        raise ValueError('Unexpected checksum of the Mandal archive')
    with tarfile.open(fileobj=BytesIO(raw),mode='r:gz') as ar:
        lines=ar.extractfile('datafile3a.txt').read().decode('ascii').splitlines()[16:]
    rows=[]
    assert len(lines)==99343
    for line in lines:
        fields = [line[a:b].strip() for a,b in [(0,7),(8,20),(21,28),(29,35),(36,43)]]
        assert fields==line.split()
        if fields[0] in IDS:
            rows.append(dict(zip(['id','mjd','flux','err','survey'],fields)))
    assert len(rows)==1011
    rows.sort(key=lambda u:(IDS.index(u['id']),float(u['mjd'])))
    write('', rows)


def project(grid, curve, lags):
    """Use samples on grid as interpolation nodes. A positive lag evaluates at t - lag."""
    t, f = grid
    u, y = curve
    x = u[None,:]-lags[:,None]
    v = np.interp(x,t,f,left=np.nan,right=np.nan)
    j = np.searchsorted(t,x).clip(1,len(t)-1)
    width = np.where((x==t[j])|(x==t[j-1]),0.,t[j]-t[j-1])
    width[~np.isfinite(v)] = np.inf
    return v,width,y


def correlate(data, cap):
    v,w,y = data
    keep = np.isfinite(w) if not cap else w<=cap
    n = keep.sum(axis=1)
    with np.errstate(divide='ignore', invalid='ignore'):
        A = np.where(keep, v, 0.)
        B = np.where(keep, y, 0.)
        # Recenter only in the common time interval, separately at each lag.
        A -= keep * (A.sum(axis=1)/n)[:,None]
        B -= keep * (B.sum(axis=1)/n)[:,None]
        r = (A*B).sum(axis=1)/np.sqrt((A*A).sum(axis=1)*(B*B).sum(axis=1))
    r[(n<MINIMUM) | (np.max(np.where(keep,v,-np.inf),axis=1)<=np.min(np.where(keep,v,np.inf),axis=1)) |
      (np.max(np.where(keep,y,-np.inf),axis=1)<=np.min(np.where(keep,y,np.inf),axis=1))] = np.nan
    return r,n


def grid(t):
    span=float(np.ptp(t))
    return np.arange(-int(.2*span),int(.5*span)+1)


def peak(lags,r):
    if not np.isfinite(r).any() or np.nanmax(r)<=0:
        return np.nan,np.nan,np.nan
    j=int(np.nanargmax(r))
    lo=hi=j
    while lo>0 and r[lo-1]>=.8*r[j]:
        lo-=1
    while hi<len(lags)-1 and r[hi+1]>=.8*r[j]:
        hi+=1
    window=slice(lo,hi+1)
    return int(lags[j]),r[j],np.average(lags[window],weights=r[window])


def scans(optical,ir,lags,lag,cases):
    i=int(np.searchsorted(lags,lag))
    assert lags[i]==lag
    a=project(optical,ir,lags)
    b=project(ir,optical,-lags)
    for case in cases:
        cap={'year':365,'half':183}.get(case,0)
        ra,na=correlate(a,cap)
        rb,nb=correlate(b,cap)
        both=(ra+rb)/2
        p,r,c=peak(lags,both)
        rec=dict(case=case,lag=lag,peak=p,r=r,cent=c,nir=na[i],nopt=nb[i],
                 at=both[i],ir=ra[i],opt=rb[i],pir=peak(lags,ra)[0],popt=peak(lags,rb)[0])
        yield rec,both


def curve(rows,field):
    return np.array([(float(r['mjd']),float(r[field])) for r in rows],dtype=float).T


def analyze():
    op,ir,tab=map(read,['echo-optical','echo-six-flux','echo-sample-lag'])
    results,profiles,deletion=[],[],[]
    for key in IDS:
        optical=curve([r for r in op if r['id']==key],'flux')
        lags=grid(optical[0])
        for band in ('W1','W2'):
            visits=[r for r in ir if r['id']==key and r['band']==band]
            source,=[r for r in tab if r['id']==key and r['band']==band]
            curves={}
            for mode in ('raw','adc'):
                lag=int(source[mode])
                curves.clear()
                for items,cases in [(visits,['base','year','half']),
                                    ([r for r in visits if int(r['visit'])],['matched'])]:
                    for rec,values in scans(optical,curve(items,mode),lags,lag,cases):
                        results.append(dict(id=key,band=band,mode=mode,**rec))
                        curves[rec['case']]=values
            # Profiles and deletion diagnostics are for the disk-corrected data.
            for j in np.flatnonzero(lags%10==0):
                profiles.append(dict(id=key,band=band,lag=lags[j],**{k:curves[k][j] for k in CASES}))
            for i,v in enumerate(visits):
                keep=visits[:i]+visits[i+1:]
                rec,_=next(scans(optical,curve(keep,'adc'),lags,int(source['adc']),['base']))
                deletion.append(dict(id=key,band=band,mjd=v['mjd'],visit=v['visit'],
                                     peak=rec['peak'],cent=rec['cent'],r=rec['r'],at=rec['at']))
    write('-iccf',results)
    write('-profile',profiles)
    write('-drop',deletion)
    print('ICCF summaries, ADC grid samples and single omissions:',len(results),len(profiles),len(deletion))


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('archive',nargs='?')
    parser.add_argument('--fetch',action='store_true')
    args=parser.parse_args()
    if args.fetch or args.archive:
        extract('--fetch' if args.fetch else args.archive)
    analyze()


if __name__=='__main__':
    main()
