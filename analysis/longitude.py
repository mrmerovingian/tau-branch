"""ASAS-SN checks for the one-day phase gap of 3C 273."""
import argparse
import csv
import hashlib
import json
import math
from collections import Counter
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path
from statistics import median
from subprocess import run

DATA = Path(__file__).resolve().parents[1]/'data'
SERVE = 'db0f41e10a70de2f'
RELEASE = '85548276addd484b7350baf89097b074d920afab0ecdef6fb997ef7de4e4af9b'
ROOT = 'https://asassn-v3.ifa.hawaii.edu/v3/'
URL = ROOT+f'r/{SERVE}/stars/57827882/lc?cols=full&format=csv'
SHA256 = 'fa59108ec41b7eacb4d691d2bc01574072c6eb8453f36a346ee1b50844ec443a'
RA,DEC = 187.2779159,2.0523886
SITES = {'CPT':(20.81,-32.38,1760),'LSC':(-70.8048,-30.1674,2198),
         'ELP':(-104.02,30.67,2070),'OGG':(-156.256,20.7075,3055)}
FIELDS = 'image band camera site jd bjd hjd mag mag_err quality detected selected ztf phase group'.split()


def hjd_utc(bjd, ra=187.277915, dec=2.052388, jd_utc=None):
    """Convert mid-exposure BJD_TDB to HJD_UTC for a fixed ICRS direction in degrees.

    The optional array jd_utc supplies actual observer epochs for evaluating
    the time scale difference and the barycentric position of the Sun.
    Without it this approximation is only intended away from UTC leap seconds.
    """
    import numpy as np
    from astropy import units as u
    from astropy.constants import c
    from astropy.coordinates import get_body_barycentric
    from astropy.time import Time
    from astropy.utils import iers

    b = np.asarray(bjd,dtype=float)
    assert b.ndim==1 and np.all(np.isfinite(b))
    with iers.conf.set_temp('auto_download',False):
        if jd_utc is None:
            t = Time(b,format='jd',scale='tdb')
        else:
            jd = np.asarray(jd_utc,dtype=float)
            assert b.shape==jd.shape and np.all(np.abs(b-jd)<0.01)
            t = Time(jd,format='jd',scale='utc')
        sun = get_body_barycentric('sun',t.tdb,ephemeris='builtin')
        scale = (t.tdb.jd1-t.utc.jd1)+(t.tdb.jd2-t.utc.jd2)
    a,d = map(math.radians,(ra,dec))
    n = (math.cos(a)*math.cos(d),math.sin(a)*math.cos(d),math.sin(d))
    light = (sum(w*x for w,x in zip(n,sun.xyz))/c).to_value(u.day)
    return (b-(scale+light)).tolist()


def site_match(rows,hjd):
    """Select one fixed site per camera independently of intraday brightness."""
    import numpy as np
    from astropy.coordinates import EarthLocation,SkyCoord
    from astropy.time import Time
    from astropy.utils import iers
    from astropy import units as u

    jd = np.array([float(v['jd']) for v in rows])
    t = Time(jd,format='jd',scale='utc')
    q = SkyCoord(RA,DEC,unit='deg')
    cams = np.array([v['camera'] for v in rows])
    residual,chosen = {},{}
    with iers.conf.set_temp('auto_download',False):
        for code,(lon,lat,height) in SITES.items():
            loc = EarthLocation.from_geodetic(lon,lat,height)
            dt = t.light_travel_time(q,'heliocentric',location=loc,ephemeris='builtin')
            residual[code] = abs((np.array(hjd)-jd)*86400-dt.to_value(u.s))
    for cam in sorted(set(cams)):
        best,runner,*_ = sorted((np.median(x[cams==cam]),k) for k,x in residual.items())
        assert best[0]<.00003 and runner[0]>.005
        assert max(residual[best[1]][cams==cam])<.00007
        chosen[cam] = best[1]
    return chosen


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def source(folder,fetch):
    path = folder/'longitude-asas.csv'
    if fetch and not path.exists():
        folder.mkdir(parents=True,exist_ok=True)
        run(['curl','-fsSL','--proto','=https','--max-time','180','--output',str(path),URL],check=True)
    raw = path.read_text().splitlines()
    head = dict(line[2:].split(': ',1) for line in raw if line.startswith('# ') and ': ' in line)
    assert head['release_id']==RELEASE and head['serve_id']==SERVE
    star = json.loads(head['object'])
    assert (star['star_id'],star['ra'],star['dec'])==(57827882,RA,DEC)
    assert json.loads(head['provenance'])['quality_version']=='Q5'
    table = [x for x in raw if not x.startswith('#')]
    assert hashlib.sha256('\n'.join(table).encode()).hexdigest()==SHA256
    rows = list(csv.DictReader(table))
    assert len(rows)==4984 and all(v['aperture']=='2' and v['field']=='F1233+02_0096' for v in rows)
    hjd = hjd_utc([r['bjd'] for r in rows],RA,DEC,[r['jd'] for r in rows])
    sites = site_match(rows,hjd)
    for r,h in zip(rows,hjd):
        r.update(hjd=f'{h:.10f}',site=sites[r['camera']])
    return rows


def emit(name,rows):
    out = DATA/(name+'.csv')
    if out.exists():
        assert rows==read(out),name
        return
    with out.open('w',newline='') as f:
        w = csv.DictWriter(f,fieldnames=rows[0],lineterminator='\n')
        w.writeheader()
        w.writerows(rows)


def classify(rows):
    dates = [F(r['hjd']) for r in read(DATA/'dense-observed.csv')]
    a,b = min(dates),max(dates)
    out = []
    for v in rows:
        r = dict(v)
        ok = r['detected']=='1' and not int(r['quality'])&1559
        h = F(r['hjd'])
        phase = (h-2458000)*86400%86400
        u = (phase-10800)%86400
        name = 'bright' if 50<=u<=43150 else 'dark' if 43250<=u<=86350 else 'edge'
        r.update(selected=str(int(ok)),ztf=str(int(a<=h<=b)),phase=f'{float(phase):.8f}',group=name)
        out.append({k:r[k] for k in FIELDS})
    return sorted(out,key=lambda r:(F(r['hjd']),r['image']))


def compare(rows):
    pairs,control = [],{'g':[],'V':[]}
    by = {}
    for v in rows:
        if v['selected']==v['ztf']=='1' and v['group']!='edge':
            by.setdefault((v['band'],v['camera']),[]).append((F(v['hjd']),v))
    for (band,cam),group in by.items():
        for (t,a),(u,b) in combinations(group,2):
            step = (u-t)*86400
            if step>300:
                continue
            d = F(b['mag'])-F(a['mag'])
            if a['group']==b['group']:
                control[band].append(abs(d))
                continue
            if a['group']=='dark':
                d = -d
            sigma = math.hypot(float(a['mag_err']),float(b['mag_err']))
            pairs.append(dict(first=a['image'],second=b['image'],band=band,camera=cam,
                              seconds=f'{float(step):.8f}',d=f'{float(d):.7f}',sigma=f'{sigma:.10f}'))
    return pairs,control


def build(folder=None,fetch=False):
    obs = source(folder,fetch) if folder else read(DATA/'longitude.csv')
    rows = classify(obs)
    emit('longitude',rows)
    pairs,control = compare(rows)
    emit('longitude-pairs',pairs)
    for band in 'g','V':
        sel = [r for r in rows if r['selected']=='1' and r['band']==band]
        print(band,'all and ZTF range:',Counter(r['group'] for r in sel),
              Counter(r['group'] for r in sel if r['ztf']=='1'))
        print('same half:',len(control[band]),'median and maximum |dm|',
              float(median(control[band])),float(max(control[band])))
    assert len(pairs)==3 and all(r['band']=='g' for r in pairs)
    diff = [F(r['d']) for r in pairs]
    print('h minimum, A there, h for A=0:',float((max(diff)-min(diff))/4),
          float((max(diff)+min(diff))/2),float(max(map(abs,diff))/2))


if __name__=='__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--source',type=Path)
    cli.add_argument('--fetch',action='store_true')
    args = cli.parse_args()
    if args.fetch and not args.source:
        cli.error('--fetch requires --source')
    build(args.source,args.fetch)
