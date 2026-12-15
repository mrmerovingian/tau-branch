"""Independent reconstruction from DR24 tables and analytic screen check."""
import csv
from collections import defaultdict
from fractions import Fraction
from hashlib import sha256
from itertools import combinations
from math import cos, hypot, inf, isclose, log10, radians, sqrt
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1] / 'data'
NAMES = {'J1028+2351':(157.09521,23.85716,58966,58937),
         'J1053+3024':(163.35587,30.40538,59541,58514)}


def load(suffix, count, digest=None):
    text = (ROOT / ('epochs'+suffix+'.csv')).read_text(encoding='utf-8')
    if digest:
        assert sha256(text.encode()).hexdigest() == digest
    result = list(csv.DictReader(text.splitlines()))
    assert len(result) == count
    return result


def eq(s, v):
    if v is None:
        assert s == ''
    else:
        assert isclose(float(s), float(v), abs_tol=3e-12, rel_tol=1e-12), (s,v)


def med(values, missing=0, side=0):
    """Middle ranks of sorted knowns after appending missing low or high entries."""
    vals = sorted(values)
    n = len(vals) + missing
    assert len(vals) > missing
    shift = missing if side == -1 else 0
    return (vals[(n-1)//2-shift] + vals[n//2-shift]) / 2


def reconstruct(name, band, cat, data, reported):
    a, d = NAMES[name][:2]
    pool = [v for v in cat if v['name']==name and v['filtercode']=='z'+band]

    def arcsec(r):
        return 3600*hypot((float(r['ra'])-a)*cos(radians(d)),float(r['dec'])-d)

    candidates = sorted([r for r in pool if arcsec(r)<.30],
                        key=lambda v: -int(v['ngoodobsrel']))
    target = candidates[0]
    assert arcsec(target)<.14
    same = [r for r in pool if all(r[k]==target[k] for k in ('field','ccdid','qid'))]
    assert sum(arcsec(r) < 2 for r in same) == 1
    refs = [r for r in same if 10 < arcsec(r) < 216 and 15.5 <= float(r['refmag']) <= 18.8
            and 0 < float(r['refchi']) <= 1.5 and
            int(r['ngoodobsrel']) >= .75*int(target['ngoodobsrel'])]
    refs = sorted(refs, key=arcsec)[:3]
    frames = defaultdict(dict)
    for k, obj in enumerate([target]+refs):
        measurements = [r for r in data if r['oid']==obj['oid']]
        assert len(measurements) == int(obj['nobsrel'])
        good = 0
        for r in measurements:
            if int(r['catflags']) != 0:
                continue
            assert float(r['exptime'])>0 and float(r['magerr'])>0
            good += 1
            assert k not in frames[r['expid']]
            frames[r['expid']][k] = r
        assert good == int(obj['ngoodobsrel'])
    chosen = {}
    for exp, group in frames.items():
        if not set(group).issuperset({1,2,3}):
            continue
        times = {Fraction(r['mjd']) + Fraction(r['exptime'])/172800 for r in group.values()}
        assert len(times) == 1
        mid = times.pop()
        if int(mid) not in chosen or mid < chosen[int(mid)][0]:
            chosen[int(mid)] = (mid,exp,group)
    offsets = [med(Fraction(g[i]['mag']) for t,e,g in chosen.values()) for i in (1,2,3)]
    out = {}
    for day, (mid,exp,g) in chosen.items():
        line = reported.pop((name,band,day))
        assert line['expid'] == exp
        eq(line['mjd'],mid)
        c = [Fraction(g[i]['mag'])-offsets[i-1] for i in (1,2,3)]
        for i in range(3):
            eq(line['c'+str(i+1)],c[i])
        zero = sorted(c)[1]
        eq(line['zero'],zero)
        raw = mag = err = None
        if 0 in g:
            raw = Fraction(g[0]['mag'])
            mag = raw - zero
            err = Fraction(g[0]['magerr'])
        for field,v in [('raw',raw),('mag',mag),('err',err)]:
            eq(line[field],v)
        out[day] = (mid,raw,mag,err,c)
    return out


def window(report, days, name, band, h):
    anchor, third = NAMES[name][2:]
    base = None
    for yr in range(4):
        row = report.pop((name,band,h,yr))
        center = anchor + yr*Fraction(1461,4)
        for key,v in [('anchor',anchor),('mjd3',third),('center',center)]:
            eq(row[key],v)
        selected = [d for d in days.values() if abs(d[0]-center) <= h]
        good = [d for d in selected if d[2] is not None]
        vals = [d[2] for d in good]
        missing = len(selected)-len(good)
        x = med(vals)
        lo, hi = (med(vals,missing,side) for side in (-1,1))
        ctl = [med((3*d[4][k]-sum(d[4]))/2 for d in selected) for k in range(3)]
        if yr == 0:
            base = x,lo,hi,ctl
        for key,v in [('total',len(selected)),('good',len(good)),('mag',x),
                      ('raw',med(d[1] for d in good)),('err',med(d[3] for d in good)),
                      ('lo',lo),('hi',hi),('delta',x-base[0]),
                      ('dlo',lo-base[2] if yr else 0),('dhi',hi-base[1] if yr else 0),
                      ('control',max(abs(z-p) for p,z in zip(base[3],ctl)))]:
            eq(row[key],v)
        if yr == 3:
            assert lo > base[2]
        if name == 'J1028+2351' and h == 100 and yr == 0:
            late = [d for d in selected if int(d[0]) > third]
            start = med(v[2] for v in late if v[2] is not None)
        if name == 'J1028+2351' and h == 100 and yr == 3:
            eq(x-start, .35057535 if band=='g' else .04434675)


def pairs(report, name, g, r):
    boxes = {0:[],1:[]}
    for yr in range(4):
        row = report.pop((name,yr))
        center = NAMES[name][2]+365.25*yr
        eq(row['center'],center)
        dates = [d for d in g if d in r and max(abs(g[d][0]-center),abs(r[d][0]-center))<=100]
        ok = [d for d in dates if None not in (g[d][2],r[d][2])]
        eq(row['total'],len(dates))
        eq(row['good'],len(ok))
        eq(row['maxdt'],max(abs(r[d][0]-g[d][0]) for d in ok))
        for key in boxes:
            boxes[key].append([])
        for band,series in [('g',g),('r',r)]:
            flux = [10**float((20-series[d][2])*Fraction(2,5)) for d in ok]
            x = med(flux)
            lo,hi = [med(flux,len(dates)-len(ok),j) for j in (-1,1)]
            for k,v in [('',x),('lo',lo),('hi',hi)]:
                eq(row[band+k],v)
            boxes[0][-1].extend([x,x])
            boxes[1][-1].extend([lo,hi])
    return boxes


def minimum_error(boxes):
    # Eliminate the intercept analytically. At slope a the least squared
    # dilation q^2 is max(1, max_ij (Rlo_i+a Glo_j)/(Rhi_j+a Ghi_i)).
    # Every ratio is monotone or constant. Enumerate all pairwise crossings
    # and the endpoints a=0 and a=+infinity, independently of the bisection.
    fs = [(y1,u1,v2,x2) for x1,x2,y1,y2 in boxes for u1,u2,v1,v2 in boxes]
    slopes = [0]
    for (p,q,r,s),(u,v,w,z) in combinations(fs,2):
        a = q*z-s*v
        b = p*z+q*w-r*v-s*u
        c = p*w-r*u
        if a and b*b >= 4*a*c:
            slopes.extend((-b+sign*sqrt(b*b-4*a*c))/(2*a) for sign in (-1,1))
        elif not a and b:
            slopes.append(-c/b)
    scores = [max((p+x*q)/(r+x*s) for p,q,r,s in fs) for x in slopes if x>=0]
    scores.append(max(q/s for p,q,r,s in fs))
    return 1.25*log10(max(1,min(scores)))


def screen(row, boxes):
    error = minimum_error(boxes)
    eq(row['error'],error)
    slope, c = float(row['slope']),float(row['intercept'])
    assert slope > 0
    q = 10**(.4*error)
    for gl,gh,rl,rh in boxes:
        assert c+slope*gh*q+1e-10 >= rl/q
        assert c+slope*gl/q-1e-10 <= rh*q
    g = boxes[-1][1]/boxes[0][0]
    r = boxes[-1][2]/boxes[0][3]
    eq(row['gmax'],g)
    eq(row['rmin'],r)
    eq(row['red'],max(0,1-(1-r)/(1-g)))


def main():
    cat = load('-catalogue',1807,'1663a4cc86a5340911b15d775227c8dd06a790f5ebab177044c8c0f785c16088')
    data = load('-observed',10311,'202a0b9331d810a37e55224a1f09150c7a6012f3dd390626cb868d0f934cdbbf')
    assert len({r['oid'] for r in data}) == 16
    days = {(r['name'],r['band'],int(r['day'])):r for r in load('-days',1550)}
    windows = {(r['name'],r['band'],int(r['width']),int(r['year'])):r for r in load('',48)}
    dates = {(r['name'],int(r['year'])):r for r in load('-pairs',8)}
    tests = {(r['name'],int(r['missing'])):r for r in load('-screen',4)}
    assert len(days) == 1550
    for name in NAMES:
        groups = [reconstruct(name,b,cat,data,days) for b in 'gr']
        for b,subset in zip('gr',groups):
            for width in (60,100,140):
                window(windows,subset,name,b,width)
        for opt,v in pairs(dates,name,*groups).items():
            screen(tests.pop((name,opt)),v)
    assert not any([days,windows,dates,tests])
    print("ZTF DR24: 10,311 catalogue detections, 1550 daily slots, 48 windows, 8 paired medians, 4 affine fits OK.")


if __name__ == '__main__':
    main()
