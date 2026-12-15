"""Two changing-look nuclei in ZTF DR24. Network access only with --fetch.

Public NASA/IPAC IRSA data, doi:10.26131/IRSA597 and doi:10.26131/IRSA598.
Positions and anchors from Dong et al., ApJ 1006, 133 (2026), CC BY 4.0.
See notes/epochs.md for data reduction, interpretation and references.
"""
from argparse import ArgumentParser
from concurrent.futures import ThreadPoolExecutor
import csv
from io import StringIO
from math import asin, cos, isfinite, radians, sin, sqrt, degrees
from pathlib import Path
from statistics import median
from subprocess import check_output
from urllib.parse import urlencode

DATA = Path(__file__).resolve().parents[1] / 'data'
HOST = 'https://irsa.ipac.caltech.edu/'
# Coordinates of the spectra in Dong et al. 2026, table 1. Pick the single
# field with the most good detections in both g and r at <0.3 arcsec.
TARGETS = {'J1028+2351': (157.09521, 23.85716, 621, 3, 2),
           'J1053+3024': (163.35587, 30.40538, 669, 3, 3)}
CATCOLS = 'oid ra dec field ccdid qid filtercode nobsrel ngoodobsrel refmag refchi'.split()
COLS = 'expid mjd exptime mag magerr catflags ra dec chi sharp magzp magzprms'.split()


def read(name):
    return list(csv.DictReader(StringIO((DATA / (name+'.csv')).read_text(encoding='utf-8'))))


def save(suffix, rows):
    out = StringIO()
    writer = csv.DictWriter(out, rows[0].keys(), lineterminator='\n')
    writer.writeheader()
    writer.writerows(rows)
    path = DATA / ('epochs'+suffix+'.csv')
    text = out.getvalue()
    if path.exists() and suffix in ('-catalogue', '-observed') and path.read_text() != text:
        raise ValueError(f'{path.name} differs from the archive, original file kept')
    if not path.exists() or path.read_text() != text:
        path.write_text(text, encoding='utf-8')


def download(url):
    raw = check_output(['curl', '-fsSL', '--proto', '=https', '--max-time', '150',
                        '--retry', '2', url])
    rows = list(csv.DictReader(StringIO(raw.decode('ascii'))))
    if not rows or 'oid' not in rows[0]:
        raise ValueError(raw[:150])
    return rows


def catalogue(name):
    ra, dec = TARGETS[name][:2]
    query = (f"SELECT {','.join(CATCOLS)} FROM ztf_objects_dr24 WHERE "
             f"CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{ra},{dec},0.06))=1 "
             "AND filtercode IN ('zg','zr') AND nobsrel>0")
    rows = download(HOST+'TAP/sync?'+urlencode(dict(LANG='ADQL', FORMAT='csv', QUERY=query)))
    return sorted([dict(name=name, **{k:r[k] for k in CATCOLS}) for r in rows],
                  key=lambda r: int(r['oid']))


def sep(row, pos):
    a, d = radians(float(row['ra'])), radians(float(row['dec']))
    p, q = map(radians, pos)
    return 7200 * degrees(asin(sqrt(sin((d-q)/2)**2 + cos(d)*cos(q)*sin((a-p)/2)**2)))


def choose(rows, name, band):
    ra, dec, field, ccd, qid = TARGETS[name]
    near = [r for r in rows if r['name']==name and r['filtercode']=='z'+band and
            tuple(int(r[k]) for k in ('field','ccdid','qid')) == (field,ccd,qid)]
    target, = [r for r in near if sep(r,(ra,dec)) < .3]
    controls = [r for r in near if 15.5 <= float(r['refmag']) <= 18.8 and
                10 < sep(r,(ra,dec)) < 216 and 0 < float(r['refchi']) <= 1.5 and
                int(r['ngoodobsrel']) * 4 >= 3 * int(target['ngoodobsrel'])]
    assert len(controls) >= 3, (name,band,len(controls))
    return [target] + sorted(controls, key=lambda r: sep(r,(ra,dec)))[:3]


def get_series(obj):
    oid = obj['oid']
    raw = download(HOST+'cgi-bin/ZTF/nph_light_curves?ID='+oid+'&FORMAT=CSV&COLLECTION=ztf_dr24')
    assert len(raw) == int(obj['nobsrel'])
    out = []
    for r in raw:
        assert r['oid'] == oid and r['filtercode'] == obj['filtercode']
        assert all(int(r[k], 0) == int(obj[k]) for k in ('field','ccdid','qid'))
        out.append(dict(oid=oid, **{k:r[k] for k in COLS}))
    print(oid,len(out),flush=True)
    return out


def fetch(reuse=False):
    with ThreadPoolExecutor(max_workers=3) as pool:
        groups = read('epochs-catalogue') if reuse else [
            r for group in pool.map(catalogue, TARGETS) for r in group]
        save('-catalogue', groups)
        wanted = []
        for name in TARGETS:
            for band in 'gr':
                selected = choose(groups, name, band)
                print(name,band,[(r['oid'],r['nobsrel']) for r in selected],flush=True)
                wanted.extend(selected)
        rows = [r for group in pool.map(get_series,wanted) for r in group]
        save('-observed', sorted(rows, key=lambda r:(int(r['oid']),int(r['expid']))))



def valid(r):
    return (int(r["catflags"]) == 0 and float(r["magerr"]) > 0 and
            float(r["exptime"]) > 0 and all(isfinite(float(r[k]))
            for k in ("mjd","mag","magerr","exptime")))


def nights(name, band, cat, obs):
    # Each UTC day contributes the first frame with every control usable.
    # The choice of frame makes no use of the target light curve.
    series = []
    selected = choose(cat, name, band)
    for obj in selected:
        raw = [r for r in obs if r['oid']==obj['oid']]
        s = {int(r['expid']):r for r in raw if valid(r)}
        assert len(raw) == len({r['expid'] for r in raw}) == int(obj['nobsrel'])
        assert len(s) == int(obj['ngoodobsrel'])
        series.append(s)
    target, *c = series
    index = {}
    for key in c[0].keys() & c[1].keys() & c[2].keys():
        frame = c[0][key]
        assert all(r[key]['mjd'] == frame['mjd'] and r[key]['exptime'] == frame['exptime']
                   for r in series if key in r)
        t = float(frame['mjd']) + float(frame['exptime'])/172800
        d = int(t)
        index[d] = min((t,key), index.get(d, (t,key)))
    base = [median(float(s[key]['mag']) for _,key in index.values()) for s in c]
    out = []
    for day, (t, key) in sorted(index.items()):
        deviations = [float(s[key]['mag']) - b for s,b in zip(c,base)]
        zero = median(deviations)
        raw = mag = err = None
        if key in target:
            raw = float(target[key]['mag'])
            mag = raw - zero
            err = float(target[key]['magerr'])
        out.append(dict(name=name,band=band,day=day,mjd=t,expid=key,raw=raw,
                        mag=mag,err=err,zero=zero,
                        c1=deviations[0],c2=deviations[1],c3=deviations[2]))
    return out


def interval(values, total):
    """Sharp bounds for a median when fewer than half the values are arbitrary."""
    missing = total - len(values)
    assert 0 <= missing < total/2
    return (median(values), median(values+[-float('inf')]*missing),
            median(values+[float('inf')]*missing))


def compare(rows, anchor, mjd3, width):
    result = []
    for year in range(4):
        center = anchor + 365.25*year
        block = [r for r in rows if abs(r['mjd']-center) <= width]
        good = [r for r in block if r['mag'] is not None]
        mag, lo, hi = interval([r['mag'] for r in good], len(block))
        control = [median(r[j] - median([r[k] for k in ('c1','c2','c3') if k != j])
                          for r in block) for j in ('c1','c2','c3')]
        if year == 0:
            initial, a, b, comparison = mag, lo, hi, control
        result.append(dict(name=rows[0]['name'],band=rows[0]['band'],anchor=anchor,
                           mjd3=mjd3,width=width,year=year,center=center,
                           total=len(block),good=len(good),
                           raw=median(r['raw'] for r in good),mag=mag,lo=lo,hi=hi,
                           delta=mag-initial,dlo=lo-b if year else 0.,dhi=hi-a if year else 0.,
                           err=median(r['err'] for r in good),
                           control=max(abs(x-y) for x,y in zip(control,comparison))))
    return result


def matched(by_band, anchor):
    # Affine relations are preserved by medians in linear flux on common days.
    dates = [{r['day']:r for r in s} for s in by_band]
    result = []
    for year in range(4):
        center = anchor + 365.25*year
        common = [d for d in dates[0].keys() & dates[1].keys()
                  if all(abs(s[d]['mjd']-center) <= 100 for s in dates)]
        good = [d for d in common if all(s[d]['mag'] is not None for s in dates)]
        row = dict(name=by_band[0][0]['name'],year=year,center=center,total=len(common),
                   good=len(good),maxdt=max(abs(dates[0][d]['mjd']-dates[1][d]['mjd'])
                                            for d in good))
        for band, s in zip("gr",dates):
            fluxes = [10**(.4*(20-s[d]['mag'])) for d in good]
            row[band],row[band+'lo'],row[band+'hi'] = interval(fluxes,len(common))
        result.append(row)
    return result


def line(boxes, error):
    """Existence of r=a*g+b with a>0 and any b through closed boxes."""
    q = 10**(.4*error)
    low, high = 0., float('inf')
    for x1,x2,y1,y2 in boxes:
        for u1,u2,v1,v2 in boxes:
            dx, dy = x2*q-u1/q, y1/q-v2*q
            if dx > 0:
                low = max(low,dy/dx)
            elif dx < 0:
                high = min(high,dy/dx)
            elif dy > 0:
                return None
    if high <= 0 or high < low:
        return None
    slope = (low+high)/2 if isfinite(high) else low + 1
    return slope, max(y1/q-slope*x2*q for x1,x2,y1,y2 in boxes)


def screen(rows, missing):
    boxes = [(v['glo'],v['ghi'],v['rlo'],v['rhi']) if missing
             else (v['g'],v['g'],v['r'],v['r']) for v in rows]
    lo = 0.
    hi = 0. if line(boxes,0.) is not None else 1.
    if hi:
        assert line(boxes,hi) is not None
        for _ in range(44):
            mid = (lo+hi)/2
            if line(boxes,mid) is None:
                lo = mid
            else:
                hi = mid
    slope, intercept = line(boxes,hi)
    # Extreme ratios allowed by the first and final window only.
    gmax, rmin = boxes[-1][1]/boxes[0][0], boxes[-1][2]/boxes[0][3]
    assert gmax < 1 and rmin < 1
    red = max(0., (rmin - gmax)/(1-gmax))
    return dict(name=rows[0]['name'],missing=int(missing),error=hi,slope=slope,
                intercept=intercept,gmax=gmax,rmin=rmin,red=red)


def compute():
    cat = read('epochs-catalogue')
    obs = read('epochs-observed')
    anchors = {r['name']:int(r['anchor']) for r in read('reactivation-mir')}
    dates = {r['name']:int(r['mjd3']) for r in read('reactivation-spectra')}
    days, windows, pairs, tests = [], [], [], []
    for name in TARGETS:
        groups = [nights(name,band,cat,obs) for band in 'gr']
        for group in groups:
            days.extend(group)
            for width in (60,100,140):
                windows.extend(compare(group,anchors[name],dates[name],width))
            post = compare([r for r in group if r['day'] > dates[name]],
                           anchors[name],dates[name],100)[-1]
            print('After spectrum 3', name, post['band'],
                  {k:round(post[k],6) for k in ('delta','dlo','dhi','control')})
        pair = matched(groups,anchors[name])
        pairs.extend(pair)
        tests.extend(screen(pair,missing) for missing in (False,True))
    for suffix, table in [('-days',days),('',windows),('-pairs',pairs),('-screen',tests)]:
        save(suffix,table)
    for row in windows:
        if row['year'] == 3 and row['width']==100:
            print(row['name'],row['band'],row['delta'],row['dlo'],row['dhi'])
    for row in tests:
        print(row)


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--fetch',action='store_true')
    parser.add_argument('--reuse-catalogue',action='store_true')
    args = parser.parse_args()
    if args.fetch:
        fetch(args.reuse_catalogue)
    compute()
