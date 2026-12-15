"""Check ASAS-SN timing, selections, paired contrasts and error thresholds offline."""
import csv
import hashlib
from collections import Counter
from fractions import Fraction as F
from itertools import permutations
from math import cos,hypot,radians,sin,sqrt
from pathlib import Path
from statistics import median

DATA = Path(__file__).resolve().parents[1]/'data'
SHA = 'ec7276e86c29e4fdd48dd0eccb653d8980a7d54cdeee2eae91975896fea8c493'


def read(name):
    with (DATA/(name+'.csv')).open() as f:
        return list(csv.DictReader(f))


def helio_delay(jd):
    """Independent low-precision check: JPL table 1, Earth-Moon barycentre."""
    t = (jd-2451545)/36525
    a = 1.00000261+.00000562*t
    e = .01671123-.00004392*t
    i = radians(-.00001531-.01294668*t)
    l = radians(100.46457166+35999.37244981*t)
    w = radians(102.93768193+.32327364*t)
    E = l-w
    for _ in range(6):
        E = l-w+e*sin(E)
    x,y = a*(cos(E)-e),a*sqrt(1-e*e)*sin(E)
    X,Y = x*cos(w)-y*sin(w),x*sin(w)+y*cos(w)
    ra,de = map(radians,(187.2779159,2.0523886))
    p = i+radians(23.43928)
    return 149597870700/299792458*(cos(de)*(X*cos(ra)+Y*cos(p)*sin(ra))+Y*sin(p)*sin(de))


def main():
    raw = (DATA/'longitude.csv').read_bytes().replace(b'\r\n',b'\n')
    assert hashlib.sha256(raw).hexdigest()==SHA
    rows = read('longitude')
    assert len(rows)==len({v['image'] for v in rows})==4984
    assert Counter(r['band'] for r in rows)=={'g':3928,'V':1056}
    assert sum(int(r['detected']) for r in rows)==4975
    stations = dict(bB='OGG',bb='OGG',cB='OGG',bF='LSC',bf='LSC',bj='LSC',br='ELP',bn='CPT')
    ztf = [F(r['hjd']) for r in read('dense-observed')]
    first,last = min(ztf),max(ztf)
    totals,inside = Counter(),Counter()
    selected = []
    for v in rows:
        assert v['site']==stations[v['camera']] and v['image'][:2]==v['camera']
        t,j,b = map(F,(v['hjd'],v['jd'],v['bjd']))
        assert 65<(b-t)*86400<74
        assert abs(float((t-j)*86400)-helio_delay(float(j)))<.08
        assert int(v['ztf'])==(first<=t<=last)
        # Start and end of a 90 s window with a 5 s guard on each side.
        x = (t%1)*86400
        assert F(v['phase'])==x
        if x-50>=10800 and x+50<=54000:
            side = 'bright'
        elif x+50<=10800 or x-50>=54000:
            side = 'dark'
        else:
            side = 'edge'
        assert side==v['group']
        keep = int(v['detected']) and not any(int(v['quality'])&(1<<bit) for bit in (0,1,2,4,9,10))
        assert int(v['selected'])==keep
        if keep:
            assert 0<F(v['mag_err'])<1
            totals[v['band'],side] += 1
            if first<=t<=last:
                inside[v['band'],side] += 1
                if side!='edge':
                    selected.append((t,v))
    assert totals=={('g','bright'):984,('g','edge'):6,('g','dark'):1792,
                    ('V','bright'):142,('V','edge'):1,('V','dark'):633}
    assert inside=={('g','bright'):859,('g','edge'):5,('g','dark'):1406,
                    ('V','bright'):41,('V','dark'):18}
    assert all(a[0]<b[0] for a,b in zip(selected,selected[1:]))

    pairs = {(v['first'],v['second']):v for v in read('longitude-pairs')}
    assert len(pairs)==3
    d,noise,control,zero,match = [],[],[],[],[]
    cams = {r['camera'] for r in pairs.values()}
    for i,(t,a) in enumerate(selected):
        for u,b in selected[i+1:]:
            if (u-t)*86400>300:
                break
            if a['band']!=b['band'] or a['camera']!=b['camera']:
                continue
            ma,mb = F(a['mag']),F(b['mag'])
            ea,eb = F(a['mag_err']),F(b['mag_err'])
            if a['group']==b['group']:
                if a['band']=='g':
                    control.append(abs(ma-mb))
                    if a['quality']==b['quality']=='0':
                        zero.append(abs(ma-mb))
                        if a['camera'] in cams and max(ea,eb)<=F('.020399537'):
                            match.append(abs(ma-mb))
                continue
            r = pairs.pop((a['image'],b['image']))
            assert r['camera']==a['camera'] and r['band']==a['band']=='g'
            assert F(r['seconds'])==(u-t)*86400 and a['quality']==b['quality']=='0'
            assert abs(float(r['sigma'])-hypot(ea,eb))<=5.01e-11
            d.append(mb-ma if a['group']=='bright' else ma-mb)
            noise.append(ea+eb)
            assert F(r['d'])==d[-1]
    assert not pairs and d==list(map(F,['.018496','.011308','.0017395']))
    # A feasible iff every pair of amplitude intervals intersects and all reach A>=0.
    assert (max(d)-min(d))/4==F('.004189125') and (max(d)+min(d))/2==F('.01011775')
    assert max(map(abs,d))/2==F('.009248') and min(d)+F('.032')==F('.0337395')
    k = max((d[i]-d[j])/(noise[i]+noise[j]) for i,j in permutations(range(3),2))
    assert F('.25200')<k<F('.25201')
    assert max(x-k*y for x,y in zip(d,noise))==min(x+k*y for x,y in zip(d,noise))
    assert F('.71701')<max(x/y for x,y in zip(d,noise))<F('.71702')
    assert min(x+y for x,y in zip(d,noise))==F('.030035536')
    for group,n,m,large,maximum in [(control,2119,'.014037',384,'.477775'),
                                    (zero,1826,'.013556',315,'.166066'),
                                    (match,877,'.010776',68,'.116216')]:
        assert len(group)==n and median(group)==F(m) and max(group)==F(maximum)
        assert sum(v>F('.032') for v in group)==large
    print('OK: 4,984 timestamps, 3 cross-phase pairs and 2,119 same-phase g controls.')


if __name__=='__main__':
    main()
