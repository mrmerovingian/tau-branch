"""Independent checks of DR24 time pairs, exact variances, nights and images."""
import argparse
import csv
import math
import struct
from collections import Counter, defaultdict
from datetime import date, timedelta
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path
from statistics import median

DATA = Path(__file__).resolve().parents[1]/'data'


def read(name):
    with (DATA/(name+'.csv')).open() as f:
        return list(csv.DictReader(f))


def close(value, expected, tol=1e-12):
    assert abs(float(value)-float(expected)) < tol,(value,expected)


def sky_distance(a,b):
    return math.hypot(float(a['dec'])-float(b['dec']),
                      (float(a['ra'])-float(b['ra']))*math.cos(math.radians(float(a['dec']))))


def pchi(x,df):
    # Explicit tails of chi-square for the observed group sizes.
    u = x/2
    y = math.erfc(math.sqrt(u))
    a = math.exp(-u)
    b = 2*math.sqrt(u/math.pi)*a
    return {1:y,2:a,3:y+b,4:(1+u)*a,5:y+b*(1+2*u/3)}[df]


def check_controls():
    refs = defaultdict(dict)
    target = read('dense-observed')
    index = {t['expid']:t for t in target}
    assert len(index)==len(target)==1190
    for r in read('rapid-controls'):
        k,o = r['expid'],r['oid']
        assert r['band']==index[k]['band'] and o!=index[k]['oid'] and o not in refs[k]
        assert int(o)<2**53 and F(r['magerr'])>0
        refs[k][o] = r
    assert len(refs)==696 and sum(map(len,refs.values()))==8593
    assert len(set().union(*(set(v) for v in refs.values())))==28
    return target,refs


def pairs(target,refs):
    cases = {}
    for i,a in enumerate(target):
        t = F(a['hjd'])-F('2400000.5')
        assert int(t)==int(F(a['mjd']))
        for j in range(i+1,len(target)):
            b = target[j]
            if b['mjd'][:5]!=a['mjd'][:5]:
                break
            if a['band']==b['band']:
                cases[i,j]=a,b
    assert len(cases)==632
    results = read('rapid')
    assert Counter(r['band'] for r in results)=={'g':204,'r':428}
    assert len({r['date'] for r in results})==210
    for r in results:
        i,j = int(r['first']),int(r['second'])
        a,b = cases.pop((i,j))
        assert (r['expid1'],r['expid2'],r['band'])==(a['expid'],b['expid'],a['band'])
        assert r['date']==str(date(1858,11,17)+timedelta(days=int(F(a['mjd']))))
        assert F(r['seconds'])==86400*(F(b['hjd'])-F(a['hjd']))>0
        f,h = refs[a['expid']],refs[b['expid']]
        controls = f.keys() & h.keys()
        n = len(controls)
        assert n==int(r['n']) and n>=8
        x = F(b['mag'])-F(a['mag'])
        delta = {k:F(h[k]['mag'])-F(f[k]['mag']) for k in controls}
        total = sum(delta.values())
        y = x-total/n
        var = F(a['magerr'])**2 + F(b['magerr'])**2
        v = var+sum((F(z[k]['magerr'])/n)**2 for z in (f,h) for k in controls)
        assert F(r['dm'])==x and F(r['control_median'])==median(delta.values())
        assert F(r['control_min'])==min(delta.values()) and F(r['control_max'])==max(delta.values())
        assert F(r['median_residual'])==x-median(delta.values())
        close(r['control_mean'],total/n)
        close(r['residual'],y)
        close(float(r['sigma_raw'])**2,var)
        close(float(r['sigma'])**2,v)
        close(float(r['z_raw'])**2,x*x/var)
        close(float(r['z'])**2,y*y/v)
        nearest = sorted(controls,key=lambda k: sky_distance(a,f[k]))[:3]
        faint = [k for k in controls if all(F(z[k]['mag'])>=F('13.2') for z in (f,h))]
        close(r['near3_residual'],x-sum(delta[k] for k in nearest)/3)
        close(r['faint_control_residual'],x-sum(delta[k] for k in faint)/len(faint))
        close(r['drop_one_max'],max(abs(x-(total-d)/(n-1)) for d in delta.values()))
        assert int(r['faint'])==all(F(t['mag'])>F('13.2') for t in (a,b))
        assert int(r['quality'])==all(F(t['chi'])<=2 and F(t['airmass'])<=2 and
                                      F(t['magzprms'])<=F('.05') for t in (a,b))
    assert not cases
    event = max(results,key=lambda r:float(r['z_raw']))
    assert (event['expid1'],event['expid2'])==('188731609','188731706')
    assert F(event['seconds'])==F('83.00796192')
    assert sum(float(r['z_raw'])>3 for r in results)==7
    assert max(float(r['z']) for r in results)<2.344
    assert sum(float(r['seconds'])<2019.45129*1.158 for r in results)==445
    return results


def error_scan(rows):
    for r in read('rapid-errors'):
        q = float(r['critical'])
        close(len(rows)*math.erfc(q/math.sqrt(2)),.05)
        for prefix,m,s in [('', 'residual','sigma'),('raw_','dm','sigma_raw')]:
            def scatter(t):
                mult = 1 if prefix else math.sqrt(1+1/int(t['n']))
                return math.hypot(float(t[s]),math.sqrt(2)*mult*float(r['extra_mag']))
            z = max(abs(float(t[m]))/scatter(t) for t in rows)
            p = 1-math.erf(z/math.sqrt(2))
            close(r[prefix+'z'],z)
            close(r[prefix+'p'],p)
            close(r[prefix+'bonf'],min(1.,p*len(rows)))
            if not prefix:
                bound = max(abs(float(t[m]))+q*scatter(t) for t in rows)
                close(r['upper_mag'],bound)
                close(2.5*math.log10(float(r['upper_ratio'])),bound)


def nights(target,refs):
    groups = defaultdict(list)
    for r in target:
        d = date(1858,11,17)+timedelta(days=int(F(r['mjd'])))
        groups[str(d),r['band']].append(r)
    table = read('rapid-nights')
    assert len(table)==279 and sum(int(r['df']) for r in table)==417
    for row in table:
        series = groups.pop((row['date'],row['band']))
        common = set.intersection(*(set(refs[t['expid']]) for t in series))
        n = len(common)
        assert n==int(row['n']) and len(series)-1==int(row['df'])
        for prefix in ['','raw_']:
            points = []
            for t in series:
                flux = F(t['mag'])
                var = F(t['magerr'])**2
                if not prefix:
                    for k in common:
                        other = refs[t['expid']][k]
                        flux -= F(other['mag'])/n
                        var += (F(other['magerr'])/n)**2
                points.append((flux,1/var))
            # Weighted variance as a sum over unordered pairs, no fitted mean.
            chi = sum(w*v*(a-b)**2 for (a,w),(b,v) in combinations(points,2))/sum(w for a,w in points)
            close(row[prefix+'chi2'],chi)
            close(row[prefix+'p'],pchi(float(chi),len(points)-1))
    assert all(len(v)==1 for v in groups.values())


def frame_check(refs):
    chip,frame = read('rapid-chip'),read('rapid-frames')
    assert len(chip)==len({r['id1'] for r in chip})==len({r['id2'] for r in chip})==288
    assert len(frame)==13 and sum(int(r['target']) for r in frame)==1
    cols = [[float(r['dm']) for r in chip if int(float(r['x'])/1024)==j] for j in range(3)]
    assert list(map(len,cols))==[79,112,97]
    assert [round(median(c),5) for c in cols]==[-.02721,-.00221,.03779]
    for row in chip:
        close(row['dm'],float(row['mag2'])-float(row['mag1']))
    for row in frame:
        o = row['oid']
        for prefix in ('','psf_','ap14_'):
            close(row[prefix+'dm'],F(row[prefix+'mag2'])-F(row[prefix+'mag1']))
            assert F(row[prefix+'dm'])>0
        if row['target']=='0':
            assert F(row['dm'])==F(refs['188731706'][o]['mag'])-F(refs['188731609'][o]['mag'])
        else:
            assert F(row['dm'])==F('0.0976906') and o=='473201200005489'
    for r in read('rapid-images'):
        assert float(r['peak'])<float(r['saturate']) and int(r['mask_peak'])&6141==0


def catalogues(folder,refs,target):
    # Fixed binary offsets for these particular BINTABLEs. No pipeline FITS reader.
    psf,aper,zp,apc = [],[],[],[]
    for key,n,m in [('316088',6617,3235),('317049',7296,3348)]:
        raw = (folder/f'rapid-{key}-psfcat.fits').read_bytes()
        other = (folder/f'rapid-{key}-sexcat.fits').read_bytes()
        def number(head,name):
            label = name.ljust(8).encode('ascii')+b'='
            return float(next(head[k+10:k+30] for k in range(0,len(head),80)
                              if head[k:k+9]==label))
        zp.append(number(raw[:5760],'MAGZP'))
        apc.append(number(other[5760:40320],'APCOR6'))
        psf.append(list(struct.iter_unpack('>iffdd8xf16xh',raw[11520:11520+n*58])))
        aper.append(list(struct.iter_unpack('>4xh48xdd80xf288xi92x',other[40320:40320+m*538])))

    def hits(point,rows,i):
        ra,dec = point
        return [v for v in rows if abs(v[i+1]-dec)<1/3600 and
                math.hypot((v[i]-ra)*math.cos(math.radians(dec)),v[i+1]-dec)<1/3600]

    chip = {(int(r['id1']),int(r['id2'])):r for r in read('rapid-chip')}
    for a in psf[0]:
        if a[-1] or not 13.2<=a[-2]+zp[0]<=16.5:
            continue
        other = hits(a[3:5],psf[1],3)
        if len(other)!=1 or other[0][-1] or hits(other[0][3:5],psf[0],3)!=[a]:
            continue
        b, = other
        row = chip.pop((a[0],b[0]))
        close(row['x'],a[1])
        close(row['y'],a[2])
        close(row['mag1'],a[-2]+zp[0])
        close(row['mag2'],b[-2]+zp[1])
    assert not chip
    for r in read('rapid-frames'):
        origin = target[699] if r['target']=='1' else refs['188731609'][r['oid']]
        position = float(origin['ra']),float(origin['dec'])
        for j in [0,1]:
            a, = hits(position,psf[j],3)
            b, = hits(position,aper[j],1)
            assert a[-1]==b[0]==b[-1]==0
            close(r['psf_mag'+str(j+1)],a[-2]+zp[j])
            close(r['ap14_mag'+str(j+1)],b[-2]+zp[j]+apc[j])
    print('OK: all PSF quadrant matches and 26 aperture measurements')


def external(folder,refs,target):
    ref = {r['expid']:r for r in target}
    record = {(e,o):d for e,v in refs.items() for o,d in v.items()}
    for b in 'gr':
        with (folder/f'rapid-control-{b}.csv').open() as f:
            for r in csv.DictReader(f):
                e,o = r['expid'],r['oid']
                if e in refs and r['catflags']=='0' and o!=ref[e]['oid'] and o.startswith('473'+('1' if b=='g' else '2')+'012'):
                    d = record.pop((e,o))
                    assert all(r[k]==d[k] for k in ['ra','dec','mag','magerr'])
    assert not record
    catalogues(folder,refs,target)
    for key,r in zip(['316088','317049'],read('rapid-images'),strict=True):
        for kind,code in [('sciimg','f'),('mskimg','h')]:
            raw=(folder/f'rapid-{key}-{kind}.fits').read_bytes()
            stop=next(i for i in range(0,len(raw),80) if raw[i:i+8]==b'END     ')
            pix=struct.unpack_from('>1764'+code,raw,2880*(1+stop//2880))
            if code=='f':
                assert max(pix)==float(r['peak'])
                pos=pix.index(max(pix))
            else:
                assert all(v in (0,2,2048,2050) for v in pix) and pix[pos]==int(r['mask_peak'])
    print('OK: 8593 archive control measurements and 2 pixel/mask pairs')


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source',type=Path)
    args=parser.parse_args()
    obs,refs=check_controls()
    rows=pairs(obs,refs)
    error_scan(rows)
    nights(obs,refs)
    frame_check(refs)
    print('OK: 632 contrasts, 279 nightly fits, 5 error scales, 288 matched sources')
    if args.source:
        external(args.source,refs,obs)
