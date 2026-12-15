"""Independent per-exposure OLS, sky checks and synthetic flux recovery."""
from hashlib import sha256
from pathlib import Path
from statistics import median, mean, stdev
import csv
import sys
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'analysis'))
import j0209_profile as jp


def read(name):
    with (ROOT/'data'/('j0209-'+name+'.csv')).open() as f:
        return list(csv.DictReader(f))


def independent(image,star,centre):
    x,y=centre
    a,b=star
    p,q=np.mgrid[-5:6,-5:6]
    p+=round(y)
    q+=round(x)
    m=(p-y)**2+(q-x)**2<=25
    p,q=p[m],q[m]
    i,j=np.mgrid[-10:11,-10:11]
    i+=round(b)
    j+=round(a)
    X=(q[:,None,None]-x+a-j)
    Y=(p[:,None,None]-y+b-i)
    def lanc(z):
        return np.where(abs(z)<4,np.sinc(z)*np.sinc(z/4),0.)
    W=lanc(X)*lanc(Y)
    template=(W*image[i,j]).sum((1,2))/W.sum((1,2))
    M=np.column_stack((template,q-x,p-y,np.ones(len(p))))
    z=image[p,q]
    beta=np.linalg.lstsq(M,z,rcond=None)[0]
    assert abs(M[:,0]@(M@beta-z))<1.e-4
    return beta[0]


def main(folder=None):
    frames=read('profile')
    table={r['expid']:r for r in read('selection')}
    blanks=read('profile-sky')
    assert len(jp.blanks())==112 and len(blanks)==140*112 and len(frames)==140
    sky={}
    for r in blanks:
        sky.setdefault(r['expid'],{})[int(r['site'])]=float(r['flux'])
    if folder:
        from astropy.io import fits
        from astropy.wcs import WCS
    for s in frames:
        idx=s['expid']
        a=table[idx]
        assert a['sha256']==s['sha256'] and abs(float(s['mjd'])-float(a['mjd']))<1.e-6
        v=sky[idx]
        assert len(v)==112
        c=median(v.values())
        assert abs(c-float(s['sky']))<1.e-12
        assert abs(median([abs(x-c) for x in v.values()])*1.482602218505602-float(s['err']))<1.e-12
        if folder:
            path=Path(folder)/(s['filefracday']+'.fits')
            assert sha256(path.read_bytes()).hexdigest()==s['sha256']
            im,h=fits.getdata(path,header=True)
            coords=WCS(h).all_world2pix(jp.COORDS,0)
            v=independent(im,coords[1],coords[0])
            b=s['band']
            diff=(21.0444-20.2662)-(14.2389-13.8522)
            use=14.2389 if b=='g' else 13.8522
            z=v*3631000*10**(-.4*(use+diff*h['CLRCOEFF']))
            assert abs(z-float(s['flux']))<1.e-10
    for y in read('profile-years'):
        cut=[s for s in frames if (s['year'],s['band'])==(y['year'],y['band'])]
        assert len(cut)==10
        f=[float(s['flux']) for s in cut]
        assert abs(mean(f)-float(y['flux']))<1.e-13
        assert abs(stdev(f)/10**.5-float(y['err']))<1.e-13
    for r in read('profile-change'):
        cut=[s for s in frames if s['band']==r['band'] and
             (r['mode']!='hit' or int(table[s['expid']]['detected']))]
        def measure(s):
            k=r['mode']
            return float(s['flux'])-float(s['sky']) if k=='sub' else float(s['flux' if k in ('all','hit') else k])
        a=mean(measure(s) for s in cut if int(s['year'])<2020)
        b=mean(measure(s) for s in cut if int(s['year'])>=2020)
        assert abs(b/a-1-float(r['change']))<1.e-11
        if r['mode']=='all':
            dots=[mean(sky[s['expid']][i] for s in cut if int(s['year'])>=2020)-
                  mean(sky[s['expid']][i] for s in cut if int(s['year'])<2020) for i in range(112)]
            assert sum(abs(x)>=abs(b-a) for x in dots)==int(r['larger'])
    # Shift a known unresolved source by whole and fractional pixels. The
    # first has an exact fit. The second tests interpolation on smooth data.
    y,x=np.mgrid[:120,:120]
    ref=(33.3,72.7)
    for target in [(82.3,35.7),(82.1,35.2)]:
        def gauss(q):
            return np.exp(-((x-q[0])**2+(y-q[1])**2)/(2*1.15**2))
        for amplitude in (-.01,0,.03):
            im=1000*(gauss(ref)+amplitude*gauss(target))+25.4-.1*x+.5*y
            seen=jp.fit(im,ref,target)
            assert abs(seen-amplitude)<(1.e-11 if target[0]==82.3 else .0002)
    print('140 frames, 15680 sky estimates, 14 seasons, shifts and synthetic controls OK',
          '(including independent pixel fits)' if folder else '(tables only)')


if __name__=='__main__':
    main(*sys.argv[1:])
