"""PSF detections at J0209 from NASA/IPAC IRSA ZTF DR24, doi:10.26131/IRSA598."""
from argparse import ArgumentParser
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
import csv
from io import StringIO
from math import asin,cos,degrees,isfinite,log,radians,sin,sqrt
from pathlib import Path
from statistics import median
from subprocess import check_output

OUTPUT = Path(__file__).resolve().parents[1]/'data'/'j0209-ztf.csv'
HOST = 'https://irsa.ipac.caltech.edu/'
RA,DEC = 32.30011,.78862
EPOCH = 58429.227584
END = 58847.
OIDS = {'400113200005667':('g',400,193),'400213200002707':('r',400,347),
        '1445107100004182':('g',1445,27),'1445207100000354':('r',1445,50)}
QUERY = ("SELECT oid,ra,dec,field,ccdid,qid,filtercode,nobsrel,ngoodobsrel,refmag,refchi "
         "FROM ztf_objects_dr24 WHERE CONTAINS(POINT('ICRS',ra,dec),"
         "CIRCLE('ICRS',32.30011,0.78862,0.000555555555556))=1 AND filtercode IN ('zg','zr')")
EXTRA = 'oid field expid ra dec exptime catflags mag magerr chi sharp magzprms limitmag'.split()


def download(path,*args):
    data = check_output(['curl','-fsSL','--proto','=https','--max-time','120','--retry','2',
                         HOST+path,*args])
    return list(csv.DictReader(StringIO(data.decode('ascii'))))


def distance(r):
    a,b = radians(float(r['ra'])),radians(float(r['dec']))
    c,d = radians(RA),radians(DEC)
    return 7200*degrees(asin(sqrt(sin((b-d)/2)**2+cos(d)*cos(b)*sin((a-c)/2)**2)))


def get(oid):
    band,field,n = OIDS[oid]
    data = download('cgi-bin/ZTF/nph_light_curves?ID='+oid+'&FORMAT=CSV&COLLECTION=ztf_dr24')
    assert len(data)==n and len({r['expid'] for r in data})==n
    out = []
    for r in data:
        assert r['oid']==oid and int(r['field'])==field and r['filtercode']=='z'+band
        if int(r['catflags'])!=0 or not all(isfinite(float(r[k])) for k in EXTRA+['mjd']):
            continue
        t,ex,m,e,chi,sharp,rms = (float(r[k]) for k in ('mjd','exptime','mag','magerr','chi','sharp','magzprms'))
        if not (ex==30 and e>0 and 0<chi<=2 and abs(sharp)<=1 and 0<rms<=.1 and distance(r)<=1):
            continue
        f = 3631000*10**(-.4*m)
        out.append(dict(band=band,mjd=t+ex/172800,flux=f,err=.4*log(10)*e*f,
                        **{k:r[k] for k in EXTRA},start=r['mjd']))
    print(oid,len(data),'catflags=0',sum(int(r['catflags'])==0 for r in data),'accepted',len(out))
    return out


def fetch():
    matched = download('TAP/sync','--get','--data-urlencode','LANG=ADQL','--data-urlencode',
                       'FORMAT=csv','--data-urlencode','QUERY='+QUERY)
    assert len(matched)==len(OIDS) and {r['oid'] for r in matched}==set(OIDS)
    for r in matched:
        assert distance(r)<.3 and int(r['nobsrel'])==OIDS[r['oid']][2]
    with ThreadPoolExecutor(max_workers=4) as pool:
        data = sorted((p for group in pool.map(get,OIDS) for p in group),key=lambda r:r['mjd'])
    assert len({r['expid'] for r in data})==len(data)
    s = StringIO()
    out = csv.DictWriter(s,fieldnames=data[0].keys(),lineterminator='\n')
    out.writeheader()
    out.writerows(data)
    if OUTPUT.exists() and OUTPUT.read_text()!=s.getvalue():
        raise ValueError('IRSA response differs from local subset. Preserved local data.')
    if not OUTPUT.exists():
        OUTPUT.write_text(s.getvalue(),encoding='utf-8')


def daily(points,k=0):
    days = defaultdict(list)
    for r in points:
        f = float(r['flux'])*10**(.4*k*float(r['magerr']))
        days[int(float(r['mjd']))].append(f)
    return len(days),median(median(x) for x in days.values())


def describe():
    with OUTPUT.open() as stream:
        data = list(csv.DictReader(stream))
    for band in ('g','r'):
        for field in ('all','400','1445'):
            for lo,hi in [(0,EPOCH),(EPOCH,END),(END,99999.)]:
                part = [r for r in data if r['band']==band and lo<float(r['mjd'])<=hi
                        and field in ('all',r['field'])]
                if not part:
                    continue
                print(band,field,lo,hi,len(part),daily(part),part[0]['mjd'],part[-1]['mjd'],
                      'limitmag',median(float(p['limitmag']) for p in part))
                if field=='all' and lo==EPOCH:
                    times = [float(p['mjd']) for p in part]
                    print('Longest gap',max((b-a,a,b) for a,b in zip(times,times[1:])))
        early = [p for p in data if p['band']==band and float(p['mjd'])<=EPOCH]
        late = [p for p in data if p['band']==band and EPOCH<float(p['mjd'])<=END]
        print('Change (nominal, lower, upper)',[daily(late,k)[1]/daily(early,-k)[1]-1
                                                for k in (0,-1,1)])
        cutoff = 21.2 if band=='g' else 20.7
        print('Deep subset',[daily([p for p in part if float(p['limitmag'])>=cutoff])
                             for part in (early,late)])


if __name__=='__main__':
    parser = ArgumentParser()
    parser.add_argument('--fetch',action='store_true')
    if parser.parse_args().fetch:
        fetch()
    describe()
