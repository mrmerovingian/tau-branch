"""Independent photometry of SDSS J020912.02+004719.0. Sources in notes/j0209.md."""
import argparse
import csv
from math import expm1, log, log10, pi
from pathlib import Path
from statistics import median
from urllib.request import urlopen

from dust_radii import DATA, C, HC_K, distance

VIZ = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source={}&-c=32.30011%20%2B0.78862&-c.rs=3&-out.all"
IRSA = "https://irsa.ipac.caltech.edu/cgi-bin/Gator/nph-query?catalog={}&spatial=Cone&objstr=32.30011%20%2B0.78862&radius=9&radunits=arcsec&outfmt=1"
# VizieR II/349/ps1 (mean PSF, AB) and II/319/las9 (aperMag3, Vega).
# survey, band, wavelength (um), native magnitude and error, m_AB-m_native, offset (arcsec).
PHOT = [
    ('PS1','g',.481,21.0444,.0238,0,.025),
    ('PS1','r',.617,20.2662,.0217,0,.025),
    ('PS1','i',.752,19.6964,.0170,0,.025),
    ('PS1','z',.866,19.4376,.0148,0,.025),
    ('PS1','y',.962,19.3073,.0527,0,.025),
    ('UKIDSS','Y',1.0305,18.862,.068,.634,.124),
    ('UKIDSS','J',1.2483,17.810,.046,.938,.124),
    ('UKIDSS','H',1.6313,17.402,.065,1.379,.124),
    ('UKIDSS','K',2.2010,16.310,.035,1.900,.124),
]
# Timlin et al. 2016 SpIES dual channel catalog, doi:10.26131/IRSA409.
# Radius (arcsec), flux and error in each IRAC channel (microJy). Last line AUTO.
APERTURES = [
    (1.44,618.96,3.1565,923.85,4.0576),
    (1.92,621.30,2.9333,924.21,3.7176),
    (2.89,616.49,2.9819,932.90,3.6186),
    (4.08,621.66,3.3679,939.88,3.9461),
    (5.76,626.65,4.0344,937.14,4.5223),
    (12.0,643.65,7.0666,923.56,7.3183),
    ('',591.11,3.6787,876.76,4.0446),
]
IRAC = 3.550,4.493
OFFSET = .198597
Z, LOGL = .786,45.13  # fixed at the values used for the WISE exercise


def verify(cache):
    def read(name, url):
        if cache:
            return (cache/('j0209-'+name)).read_text().splitlines()
        with urlopen(url,timeout=60) as response:
            return response.read().decode().splitlines()
    for name,cat,uid,ident in (('PS1','II/349/ps1','objID','108940323001426777'),
                               ('UKIDSS','II/319/las9','ID','433855991513')):
        lines = read(cat.replace('/','-')+'.tsv', VIZ.format(cat))
        h,_,_,values = (l.split('\t') for l in lines if l.strip() and not l.startswith('#'))
        d = {k:v.strip() for k,v in zip(h,values)}
        assert d[uid] == ident
        for survey,band,_,mag,err,_,sep in PHOT:
            if name == survey:
                key = band+'mag'+('1' if band=='J' else '')
                assert (float(d[key]),float(d['e_'+key]),float(d['_r'])) == (mag,err,sep)
    for cat in ('spiesch1','spiesch2','spiesch12'):
        lines = read(cat+'.txt',IRSA.format(cat))
        begin = next(i for i,l in enumerate(lines) if l.startswith('|'))
        h = lines[begin]
        rows = [l for l in lines[begin+4:] if l.strip()]
        if cat!='spiesch12':
            assert not rows
            continue
        row, = rows
        end = [i for i,c in enumerate(h) if c=='|']
        d = {h[a+1:b].strip():row[a:b].strip() for a,b in zip(end,end[1:])}
        assert float(d['dist']) == OFFSET
        for ch in ['ch1','ch2']:
            assert d['flags_'+ch].startswith('(2.0,') and d['high_rel_'+ch]=='2'
        for i,(radius,*v) in enumerate(APERTURES,1):
            field = 'aper_'+str(i) if radius else 'auto'
            measured = [float(d['_'.join([prefix,field,ch])]) for ch in ['ch1','ch2']
                        for prefix in ['flux','fluxerr']]
            assert measured == v
    print('Matched VizieR and all three SpIES catalogs.')


def write(name,fields,rows):
    with (DATA/('j0209'+name+'.csv')).open('w',newline='') as f:
        w = csv.writer(f,lineterminator='\n')
        w.writerow(fields.split())
        w.writerows(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    src = parser.add_mutually_exclusive_group()
    src.add_argument('--verify-archive',action='store_true',help='Compare with five public cone queries')
    src.add_argument('--cache',type=Path,help='Validate local responses instead')
    args = parser.parse_args()
    if args.verify_archive or args.cache:
        verify(args.cache)
    catalog, apertures, stars = [],[],[]
    for name,b,w,m,e,off,sep in PHOT:
        f = 3631000*10**(-.4*(m+off))
        catalog.append((name,b,w,f,f*log(10)*.4*e,sep,m,e,off))
    norm = 4*pi*distance(Z)**2 * C*1e4 * 1e-26 / 10**LOGL
    for i,(radius,*v) in enumerate(APERTURES,1):
        f1,e1,f2,e2 = [q/1000 for q in v]
        apertures.append((i if radius else 'AUTO',radius,f1,e1,f2,e2,
                          f1*norm/IRAC[0],f2*norm/IRAC[1]))
    _,_,f1,e1,f2,e2,x1,x2 = apertures[1]
    for i,(flux,err) in enumerate(((f1,e1),(f2,e2))):
        catalog.append(('SpIES','IRAC'+str(i+1),IRAC[i],flux,err,OFFSET,'','',''))
    _,_,K,fk,_,_,_,ek,_ = catalog[8]
    for Tmin in range(2000,4501,50):
        h = HC_K*(1+Z)/Tmin
        ratio = (K/IRAC[1])**3*expm1(h/K)/expm1(h/IRAC[1])
        for k in (0,2):
            upper = fk*10**(.4*k*ek)*ratio
            need = f2-k*e2-IRAC[1]/norm
            stars.append((Tmin,k,upper,need,2.5*log10(need/upper)))
    write('','survey band wave flux err sep mag magerr abadd',catalog)
    write('-apertures','aperture radius f1 e1 f2 e2 x1 x2',apertures)
    write('-stars','Tmin k upper need delta',stars)
    print('SpIES AB colour, ratios',-2.5*log10(f1/f2),x1,x2)
    with (DATA/'echo-six-flux.csv').open() as f:
        target = [r for r in csv.DictReader(f) if r['id']=='1716222']
    for band in ('W1','W2'):
        raw = [float(r['raw']) for r in target if r['band']==band]
        print(band,'raw',min(raw),median(raw),max(raw))
    print('Stellar screen tests',*[r for r in stars if r[0] in (2500,3000)],sep='\n')


if __name__=='__main__':
    main()
