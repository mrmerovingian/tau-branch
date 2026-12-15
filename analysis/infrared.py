"""Independent NEOWISE measurements for the two CL nuclei selected by epochs.py.
Inputs: Dong et al. 2026, ApJ 1006, 133 (CC BY 4.0), NASA/IPAC IRSA, CC0.
Use --fetch to query public tables. See notes/infrared.md.
"""
import csv
from argparse import ArgumentParser
from concurrent.futures import ThreadPoolExecutor
from io import StringIO
from math import cos, hypot, isfinite, radians
from pathlib import Path
from statistics import median, mean
from subprocess import check_output

DATA = Path(__file__).resolve().parents[1] / 'data'
CENTRES = {'J1028+2351':(157.09521,23.85716), 'J1053+3024':(163.35587,30.40538)}
URL = "https://irsa.ipac.caltech.edu/cgi-bin/Gator/nph-query?"
ALL = "designation,ra,dec,w1mpro,w2mpro,w1sigmpro,w2sigmpro,cc_flags,ext_flg,var_flg,ph_qual"
NEO = ("mjd,ra,dec,w1mpro,w1sigmpro,w2mpro,w2sigmpro,cc_flags,qual_frame,qi_fact,"
       "moon_masked,ph_qual,saa_sep,satnum,scan_id,frame_num,w1rchi2,w2rchi2,w1sat,w2sat,nb,na")


def read(name):
    with (DATA/(name+'.csv')).open(encoding='utf-8') as f:
        return list(csv.DictReader(f))


def save(suffix, rows):
    f = StringIO()
    writer = csv.DictWriter(f, fieldnames=rows[0].keys(), lineterminator='\n')
    writer.writeheader()
    writer.writerows(rows)
    path = DATA/('infrared'+suffix+'.csv')
    if path.exists():
        if path.read_text(encoding='utf-8') == f.getvalue():
            return
        if suffix in ('-field','-observed'):
            raise ValueError(f'{path.name} differs from current archive, local table kept')
    path.write_text(f.getvalue(), encoding='utf-8')


def query(catalog, pos, radius, cols):
    ra, dec = pos
    url = (URL+f'catalog={catalog}&spatial=Cone&objstr={ra}%20%2B{dec}'
           f'&radius={radius}&radunits=arcsec&outfmt=1&selcols={cols}')
    raw = check_output(['curl','-fsSL','--proto','=https','--retry','2','--max-time','150',url])
    lines = raw.decode('ascii').splitlines()
    head = next((s for s in lines if s.startswith('|')), None)
    if not head:
        raise ValueError(raw[:220])
    edges = [i for i,c in enumerate(head) if c == '|']
    keys = {head[a+1:b].strip():slice(a+1,b) for a,b in zip(edges,edges[1:])}
    rows = [{k:s[keys[k]].strip() for k in cols.split(',')}
            for s in lines if s.strip() and not s.startswith(('|','\\'))]
    assert len(rows) == next(int(s.split('=')[1]) for s in lines if s.startswith('\\RowsRetrieved'))
    return rows


def field(name):
    rows = query('allwise_p3as_psd',CENTRES[name],360,ALL)
    return [dict(name=name,**r) for r in sorted(rows,key=lambda r:r['designation'])]


def pos(r):
    return float(r['ra']),float(r['dec'])


def arcsec(r, centre):
    a,d = pos(r)
    return 3600*hypot((a-centre[0])*cos(radians(centre[1])),d-centre[1])


def select(rows, name):
    local = [r for r in rows if r['name']==name]
    target, = [r for r in local if arcsec(r,CENTRES[name]) < 1]
    refs = [r for r in local if 20 < arcsec(r,CENTRES[name]) < 340 and
            r['ext_flg']=='0' and r['cc_flags'][:2]=='00' and r['ph_qual'][:2]=='AA' and
            all(11<=float(r[k])<=14.5 for k in ('w1mpro','w2mpro')) and
            not any(q!=r and arcsec(q,pos(r))<15 for q in local)]
    refs.sort(key=lambda r:arcsec(r,CENTRES[name]))
    print(name,target['designation'],len(refs),[r['designation'] for r in refs[:5]],flush=True)
    return [target]+refs[:5]


def get(entry):
    name,idx,centre = entry
    rows = query('neowiser_p1bs_psd',centre,2,NEO)
    print(name,idx,len(rows),flush=True)
    return [dict(name=name,idx=idx,**r) for r in sorted(rows,key=lambda r:float(r['mjd']))]


def fetch(reuse):
    with ThreadPoolExecutor(max_workers=3) as pool:
        rows = read('infrared-field') if reuse else [
            r for group in pool.map(field,CENTRES) for r in group]
        save('-field',rows)
        requests = [(name,idx,CENTRES[name] if idx==0 else pos(r))
                    for name in CENTRES for idx,r in enumerate(select(rows,name))]
        save('-observed',[r for group in pool.map(get,requests) for r in group])


def frame_ok(row):
    return (int(row['qual_frame']) == 10 and float(row['qi_fact']) == 1
            and row['moon_masked'] == '00' and float(row['saa_sep']) >= 5)


def good(row):
    return (frame_ok(row) and row['cc_flags']=='0000' and row['satnum']=='0000'
            and row['nb']=='1' and all(k in 'ABC' for k in row['ph_qual'][:2])
            and all(isfinite(float(row['w'+i+'mpro'])) and
                    0 < float(row['w'+i+'sigmpro']) <= .30 and
                    float(row['w'+i+'sat'])==0 for i in '12'))


def groups(rows):
    visits = []
    for r in sorted(rows,key=lambda r:float(r['mjd'])):
        if not visits or float(r['mjd']) - float(visits[-1][-1]['mjd']) > 10:
            visits.append([])
        visits[-1].append(r)
    return visits


def key(r):
    return r['scan_id'], r['frame_num']


def med_bounds(values, missing):
    # The median is coordinatewise monotone. The endpoint lists allow at
    # most one of the available comparisons to be discarded at each frame.
    assert 0 <= missing < len(values)
    lo = median([v[0] for v in values]+[-float('inf')]*missing)
    hi = median([v[1] for v in values]+[float('inf')]*missing)
    return lo, hi


def summarise(name, field_rows, raw):
    chosen = select(field_rows, name)
    # Reject possible variables identified before NEOWISE in the comparison set.
    controls = [j for j, row in enumerate(chosen) if j and
                all(flag in '0123' for flag in row['var_flg'][:2])]
    assert len(controls)>=3
    observations = [r for r in raw if r['name']==name]
    samples = [{key(r):r for r in observations if int(r['idx'])==j and good(r)}
               for j in range(len(chosen))]
    base = {(j,i):median(float(r['w'+i+'mpro']) for r in samples[j].values())
            for j in controls for i in '12'}
    series, checks, approximate = [], {}, {}
    for k,visit in enumerate(groups(observations),1):
        target = [r for r in visit if r['idx']=='0']
        mjd = median(float(r['mjd']) for r in target)
        frames = {}
        for f in sorted({key(r) for r in visit}):
            active = [j for j in controls if f in samples[j]]
            if len(active)>=3:
                frames[f]=active
        kept = [f for f in frames if f in samples[0]]
        record = dict(name=name,visit=k,mjd=mjd,total=len(frames),n=len(kept))
        for i in '12':
            mag,err = 'w'+i+'mpro','w'+i+'sigmpro'
            control = {j:[] for j in controls}
            corrected, intervals, zero = [], [], []
            for f,active in frames.items():
                residual = {j:float(samples[j][f][mag])-base[j,i] for j in active}
                omit = {j:median(v for r,v in residual.items() if r!=j) for j in active}
                for j in active:
                    control[j].append(residual[j]-omit[j])
                if f in samples[0]:
                    corr = median(residual.values())
                    x = float(samples[0][f][mag])
                    corrected.append(x-corr)
                    zero.append(corr)
                    variants = [corr]+list(omit.values())
                    intervals.append((x-max(variants),x-min(variants)))
            checks[k,i] = {j:median(v) for j,v in control.items() if len(v)>=3}
            record['raw'+i] = median(float(samples[0][f][mag]) for f in kept)
            record['zero'+i] = median(zero)
            record['w'+i] = median(corrected)
            record['err'+i] = median(float(samples[0][f][err]) for f in kept)
            record['lo'+i],record['hi'+i] = med_bounds(intervals,len(frames)-len(kept))
            # Simple per-band means on the published error cut, no LOWESS.
            approximate[k,i] = mean(float(r[mag]) for r in target
                                    if r[err] not in ('null','') and 0<float(r[err])<=.30)
        series.append(record)
    return series,checks,approximate


def changes(series, checks, approximate, report):
    anchor = int(report['anchor'])
    start,end = [min(series,key=lambda r:abs(r['mjd']-t))
                 for t in (anchor,anchor+730.5)]
    assert abs(start['mjd']-anchor)<3 and abs(end['mjd']-anchor-730.5)<3
    v,w = start['visit'],end['visit']
    rows = []
    for i in '12':
        later = [r for r in series if r['visit']>v]
        peak = max(later,key=lambda r:r['w'+i])
        highest = max(later,key=lambda r:approximate[r['visit'],i])['visit']
        controls = checks[v,i].keys() & checks[w,i].keys()
        assert len(controls)>=3
        drift = max(abs(checks[w,i][j]-checks[v,i][j]) for j in controls)
        rows.append(dict(name=start['name'],band='W'+i,start=v,end=w,mjd0=start['mjd'],
                         mjd2=end['mjd'],delta=end['w'+i]-start['w'+i],
                         lo=end['lo'+i]-start['hi'+i],hi=end['hi'+i]-start['lo'+i],
                         raw=end['raw'+i]-start['raw'+i],control=drift,
                         peak=peak['w'+i]-start['w'+i],peak_visit=peak['visit'],
                         peak_mjd=peak['mjd'],ref=report['w'+i],ref_err=report['err'+i],
                         mean_peak=approximate[highest,i]-approximate[v,i],
                         mean_peak_visit=highest,controls=len(controls)))
    return rows


def matching(name, trials, days, anchor):
    rows = []
    for band in 'gr':
        source = [r for r in days if r['name']==name and r['band']==band]
        for width in (20,100):
            windows = []
            for j,year in enumerate((0,2)):
                center = trials[0]['mjd'+str(year)] if width==20 else anchor+365.25*year
                selected = [r for r in source if abs(float(r['mjd'])-center)<=width]
                x = [float(r['mag']) for r in selected if r['mag']]
                lo,hi = med_bounds([(s,s) for s in x],len(selected)-len(x))
                windows.append((len(x),len(selected),median(x),lo,hi))
            a,b = windows
            rows.append(dict(name=name,band=band,width=width,n0=a[0],total0=a[1],
                             n2=b[0],total2=b[1],delta=b[2]-a[2],lo=b[3]-a[4],hi=b[4]-a[3]))
    return rows


def steady_fraction(tests, matches):
    # Conditional W1 and r comparison. Each estimate of a state is allowed
    # a further error of at most e mag, hence 2e in the difference.
    output = []
    for infrared in tests:
        if infrared['band']!='W1':
            continue
        for red in matches:
            if red['name']!=infrared['name'] or red['band']!='r':
                continue
            for step in range(11):
                e = step / 100
                upper = 10**(-.4*(infrared['lo']-2*e))
                lower = 10**(-.4*(red['hi']+2*e))
                limit = max(0.,(lower-upper)/(1-upper)) if upper < 1 else 0.
                output.append(dict(name=red['name'],width=red['width'],error=e,
                                   w1_upper=upper,r_lower=lower,fraction=limit))
    return output


def compute():
    targets = {r['name']:r for r in read('reactivation-mir')}
    fields,raw,days = [read(name) for name in ('infrared-field','infrared-observed','epochs-days')]
    visits, tests, matches = [], [], []
    for name in CENTRES:
        series,checks,approx = summarise(name,fields,raw)
        result = changes(series,checks,approx,targets[name])
        visits.extend(series)
        tests.extend(result)
        matches.extend(matching(name,result,days,int(targets[name]['anchor'])))
    order = ['name','visit','mjd','total','n','raw1','raw2','zero1','zero2',
             'w1','w2','err1','err2','lo1','hi1','lo2','hi2']
    save('',[{k:r[k] for k in order} for r in visits])
    save('-change',tests)
    save('-match',matches)
    save('-grey',steady_fraction(tests,matches))
    print(len(visits),'visits,',sum(v['n'] for v in visits),'clean pairs')
    for r in tests:
        print(r['name'],r['band'],*[round(r[k],4) for k in ('delta','lo','hi','peak')])


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--fetch',action='store_true')
    parser.add_argument('--reuse-field',action='store_true')
    args = parser.parse_args()
    if args.fetch:
        fetch(args.reuse_field)
    compute()
