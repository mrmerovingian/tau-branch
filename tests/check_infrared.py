"""Independent check using exact rational magnitudes and explicit rank bounds."""
import csv
from collections import defaultdict
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations
from math import cos, hypot, isclose, radians, sin, sqrt, asin
from pathlib import Path

DATA = Path(__file__).resolve().parents[1] / 'data'
SOURCES = {
    'J1028+2351':(157.09521,23.85716,58966,(.42,.18),(.38,.08)),
    'J1053+3024':(163.35587,30.40538,59541,(.49,.03),(.34,.04))
}


def read(name, count, sha=None):
    raw = (DATA/(name+'.csv')).read_text(encoding='utf-8')
    if sha:
        assert sha256(raw.encode()).hexdigest()==sha
    rows = list(csv.DictReader(raw.splitlines()))
    assert len(rows)==count
    return rows


def eq(actual, expected):
    assert isclose(float(actual),float(expected),abs_tol=3e-10,rel_tol=0), (actual,expected)


def mid(values, low_missing=0, high_missing=0):
    values = sorted(values)
    n = len(values)+low_missing+high_missing
    assert n>0 and 2*max(low_missing,high_missing)<n
    return (values[(n-1)//2-low_missing]+values[n//2-low_missing])/2


def distance(r,ra,dec):
    h = sin(radians(float(r['dec'])-dec)/2)**2
    h += cos(radians(dec))*cos(radians(float(r['dec'])))*sin(radians(float(r['ra'])-ra)/2)**2
    return 7200*asin(sqrt(h))*180/3.141592653589793


def refs(name,field,raw):
    ra, dec = SOURCES[name][:2]
    local = [s for s in field if s['name']==name]
    ordered = sorted(local,key=lambda r:distance(r,ra,dec))
    assert distance(ordered[0],ra,dec)<.15 and distance(ordered[1],ra,dec)>18
    selected = [ordered[0]]
    for r in ordered:
        if (20<distance(r,ra,dec)<340 and r['ph_qual'].startswith('AA')
            and r['cc_flags'].startswith('00') and int(r['ext_flg'])==0
            and min(float(r['w1mpro']),float(r['w2mpro']))>=11
            and max(float(r['w1mpro']),float(r['w2mpro']))<=14.5
            and sum(distance(s,float(r['ra']),float(r['dec']))<15 for s in local)==1):
            selected.append(r)
    assert len(selected)>=6
    use = set()
    for i,s in enumerate(selected[:6]):
        x,y = (float(s['ra']),float(s['dec'])) if i else (ra,dec)
        matches = [r for r in raw if int(r['idx'])==i]
        assert matches and max(distance(r,x,y) for r in matches)<2.01
        if i and all(v.isdigit() and int(v)<4 for v in s['var_flg'][:2]):
            use.add(i)
    assert use==({1,2,3,4,5} if name=='J1028+2351' else {2,3,4,5})
    return use


def accepted(r):
    if (r['qual_frame'],r['cc_flags'],r['satnum'],r['moon_masked'],r['nb']) != (
            '10','0000','0000','00','1'):
        return False
    if float(r['qi_fact'])!=1 or float(r['saa_sep'])<5:
        return False
    for i in (1,2):
        b = f'w{i}'
        if (r['ph_qual'][i-1] not in 'ABC' or r[b+'sat']=='null' or
                float(r[b+'sat'])!=0 or r[b+'mpro']=='null' or
                r[b+'sigmpro']=='null' or not 0 < F(r[b+'sigmpro']) <= F(3,10)):
            return False
    return True


def build(name,field,raw,reports):
    use = refs(name,field,raw)
    frames = defaultdict(dict)
    clean = defaultdict(dict)
    for r in raw:
        identity = r['scan_id'],int(r['frame_num'])
        index = int(r['idx'])
        assert index not in frames[identity]
        frames[identity][index]=r
        if accepted(r):
            clean[identity][index]=r
    for entries in frames.values():
        assert len({r['mjd'] for r in entries.values()}) == 1
    baseline = {(j,b):mid(F(row[b+'mpro']) for row in raw if int(row['idx'])==j and
                          accepted(row)) for j in use for b in ('w1','w2')}
    time = {i:F(next(iter(v.values()))['mjd']) for i,v in frames.items()}
    # Check independently that no exposure is ambiguous between two visits.
    groups = defaultdict(list)
    for key,t in time.items():
        v = min(range(1,22),key=lambda i:abs(t-F(reports[i]['mjd'])))
        assert abs(t-F(reports[v]['mjd'])) < 10
        groups[v].append(key)
    assert all(float(reports[i+1]['mjd'])-float(reports[i]['mjd'])>130 for i in range(1,21))
    means, comparisons = {}, {}
    for j,keys in groups.items():
        row = reports[j]
        targets = [frames[k][0] for k in keys if 0 in frames[k]]
        eq(row['mjd'],mid(F(r['mjd']) for r in targets))
        chosen = [k for k in keys if len(use.intersection(clean[k]))>=3]
        measured = [k for k in chosen if 0 in clean[k]]
        assert (len(measured),len(chosen))==(int(row['n']),int(row['total']))
        missing = len(chosen)-len(measured)
        for i in (1,2):
            b = f'w{i}'
            y = [F(r[b+'mpro']) for r in targets if r[b+'sigmpro']!='null'
                 and 0<F(r[b+'sigmpro'])<=F(3,10)]
            means[j,i] = sum(y)/len(y)
            zero, raw_target, errs = [],[],[]
            test, lower, upper = [],[],[]
            controls = defaultdict(list)
            for k in chosen:
                d = {idx:F(clean[k][idx][b+'mpro'])-baseline[idx,b]
                     for idx in use.intersection(clean[k])}
                for idx in d:
                    controls[idx].append(d[idx]-mid(setval for col,setval in d.items() if col!=idx))
                if 0 not in clean[k]:
                    continue
                t = clean[k][0]
                m = F(t[b+'mpro'])
                raw_target.append(m)
                errs.append(F(t[b+'sigmpro']))
                zero.append(mid(d.values()))
                # Median of differences gives the same correction, including ties.
                diffs = [m-v for v in d.values()]
                test.append(mid(diffs))
                options = [mid(s) for n in (len(d)-1,len(d)) for s in combinations(diffs,n)]
                lower.append(min(options))
                upper.append(max(options))
            comparisons[j,i]={u:mid(z) for u,z in controls.items() if len(z)>=3}
            expected = dict(w=mid(test),raw=mid(raw_target),zero=mid(zero),err=mid(errs),
                            lo=mid(lower,missing),hi=mid(upper,0,missing))
            for field, x in expected.items():
                eq(row[field+str(i)],x)
    return means,comparisons


def changes(name,raw,field,visits,changes):
    v = {int(z['visit']):z for z in visits if z['name']==name}
    assert len(v)==21
    mean,control = build(name,field,[z for z in raw if z['name']==name],v)
    first,last = (13,17) if name=='J1028+2351' else (16,20)
    for i in (1,2):
        record = changes[name,f'W{i}']
        assert int(record['start'])==first and int(record['end'])==last
        eq(record['mjd0'],v[first]['mjd'])
        eq(record['mjd2'],v[last]['mjd'])
        assert abs(float(record['mjd0'])-SOURCES[name][2])<1
        assert abs(float(record['mjd2'])-SOURCES[name][2]-730.5)<2
        def diff(p,q=None,visit=last):
            return F(v[visit][p+str(i)])-F(v[first][(q or p)+str(i)])
        for col,p,q in [('delta','w','w'),('raw','raw','raw'),('lo','lo','hi'),('hi','hi','lo')]:
            eq(record[col],diff(p,q))
        assert 0<float(record['lo'])<=float(record['delta'])<=float(record['hi'])
        sample = set(control[first,i]).intersection(control[last,i])
        eq(record['controls'],len(sample))
        eq(record['control'],max(abs(control[first,i][u]-control[last,i][u]) for u in sample))
        assert float(record['lo'])>float(record['control'])
        y = [(diff('w',visit=j),j) for j in range(first+1,22)]
        peak,j = max(y)
        eq(record['peak'],peak)
        eq(record['peak_visit'],j)
        eq(record['peak_mjd'],v[j]['mjd'])
        alt,p = max((mean[k,i]-mean[first,i],k) for k in range(first+1,22))
        eq(record['mean_peak'],alt)
        eq(record['mean_peak_visit'],p)
        eq(record['ref'],SOURCES[name][i+2][0])
        eq(record['ref_err'],SOURCES[name][i+2][1])


def compare_optical(record,days,change):
    source,band,h = record['name'],record['band'],int(record['width'])
    def block(year):
        center = (F(change[f'mjd{year}']) if h==20 else
                  SOURCES[source][2] + year*F(1461,4))
        a = [r['mag'] for r in days if r['name']==source and r['band']==band
             and abs(F(r['mjd'])-center)<=h]
        values = [F(m) for m in a if m]
        missing = len(a)-len(values)
        assert len(values)==int(record[f'n{year}']) and len(a)==int(record[f'total{year}'])
        return mid(values),mid(values,missing),mid(values,0,missing)
    a,b=block(0),block(2)
    eq(record['delta'],b[0]-a[0])
    eq(record['lo'],b[1]-a[2])
    eq(record['hi'],b[2]-a[1])
    assert b[1]>a[2]


def main():
    field = read('infrared-field',872,'b3734d3d0577d55914b11148540853b808f828b500cf7eaa577248842d9fa249')
    obs = read('infrared-observed',3376,'f29bf025f135b6e7dca576edc1fd3c43a9d63c56a513358f85202683ad943d05')
    visits = read('infrared',42)
    assert sum(int(x['n']) for x in visits)==387
    check = {(z['name'],z['band']):z for z in read('infrared-change',4)}
    for name in SOURCES:
        changes(name,obs,field,visits,check)
    days = read('epochs-days',1550)
    matches = {(z['name'],z['band'],int(z['width'])):z for z in read('infrared-match',8)}
    for n in SOURCES:
        for b in 'gr':
            for h in (20,100):
                compare_optical(matches[n,b,h],days,check[n,'W1'])
    fractions = {(z['name'],int(z['width']),F(z['error'])):z for z in read('infrared-grey',44)}
    for n in SOURCES:
        for h in (20,100):
            for i in range(11):
                row = fractions[n,h,F(i,100)]
                u = 10**((i/50-float(check[n,'W1']['lo']))/2.5)
                r = 10**((-i/50-float(matches[n,'r',h]['hi']))/2.5)
                eq(row['w1_upper'],u)
                eq(row['r_lower'],r)
                # Explicit feasibility of r <= f + (1-f)*u, without dividing.
                a,b = 0.,1.
                for _ in range(60):
                    f = (a+b)/2
                    if r<=f+(1-f)*u:
                        b = f
                    else:
                        a = f
                eq(row['fraction'],b)
    print('Verified 3376 NEOWISE detections, 42 visits, 4 changes, 8 optical comparisons, 44 fractions.')


if __name__ == '__main__':
    main()
