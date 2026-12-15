"""3C 273 intranight ZTF DR24 contrasts and the 2022-03-03 frame check."""
import argparse
import csv
import hashlib
import math
import struct
from collections import defaultdict
from datetime import date, timedelta
from decimal import Decimal as D
from io import StringIO
from itertools import combinations
from pathlib import Path
from statistics import median, NormalDist, mean
from subprocess import run

DATA = Path(__file__).resolve().parents[1] / 'data'
ZTF = 'https://irsa.ipac.caltech.edu/'
IDS = ('188731609', '188731706')
KEYS = ('316088', '317049')
POS = (187.277915, 2.052388)
INPUT = '675327e0b9bf7e546c0bba23f8b108e87aef7fe97d946e4bd6f354452b84e96a'
CONTROL_KEYS = ['band','oid','expid','mag','magerr','ra','dec']
EXTRA = (0.,.005,.01,.015,.02)
EPOCH = date(1858,11,17)


def sources():
    for band in 'gr':
        yield (f'control-{band}.csv', ZTF+'cgi-bin/ZTF/nph_light_curves?'
               f'POS=CIRCLE+187.277915+2.052388+0.15&BANDNAME={band}'
               '&MAG=12.5+16.5&FORMAT=CSV&COLLECTION=ztf_dr24')
    yield 'meta.csv', ZTF+'ibe/search/ztf/products/sci?POS=187.277915,2.052388&WHERE=obsjd%20BETWEEN%202459641.815%20AND%202459641.825&ct=csv'
    for key in KEYS:
        for kind in ['sciimg','mskimg','psfcat','sexcat']:
            url = (ZTF+f'ibe/data/ztf/products/sci/2022/0303/{key}/'
                   f'ztf_20220303{key}_000473_zr_c01_o_q2_{kind}.fits')
            if kind.endswith('img'):
                url += '?center=187.277915,2.052388&size=41px&gzip=false'
            yield f'{key}-{kind}.fits',url


def fetch(folder):
    folder.mkdir(exist_ok=True, parents=True)
    for name,url in sources():
        path = folder/('rapid-'+name)
        if not path.exists():
            print('Fetch',name,flush=True)
            run(['curl','--proto','=https','-fsSL','--retry','1','--max-time','300',
                 '--output',str(path),url],check=True)


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def encode(rows):
    out = StringIO()
    writer = csv.DictWriter(out,fieldnames=rows[0].keys(),lineterminator='\n')
    writer.writeheader()
    writer.writerows(rows)
    return out.getvalue().encode('ascii')


def emit(name, rows):
    path = DATA/(name+'.csv')
    raw = encode(rows)
    if path.exists() and path.read_bytes()!=raw:
        # The last digits of erfc and the normal quantile can depend on libm.
        old = read(path)
        def same(r,s):
            return tuple(r)==tuple(s) and all(
                math.isclose(float(s[k]),v,rel_tol=1e-13,abs_tol=1e-15)
                if isinstance(v,float) else s[k]==str(v) for k,v in r.items())
        if len(old)!=len(rows) or not all(same(r,s) for r,s in zip(rows,old)):
            raise ValueError(f'Check changed results before replacing {path.name}')
    if not path.exists():
        path.write_bytes(raw)


def fits(folder, key, kind):
    """Specific public ZTF image cutouts and PSF / SExtractor BINTABLEs."""
    raw = (folder/f'rapid-{key}-{kind}.fits').read_bytes()
    offset, head = 0, {}
    for _ in range(2):
        for pos in range(offset,len(raw),80):
            line = raw[pos:pos+80].decode('ascii')
            if line.startswith('END     '):
                break
            if line[8:10]=='= ':
                val = line[10:].strip()
                head[line[:8].strip()] = val.split("'")[1].strip() if val.startswith("'") else val.split('/')[0].strip()
        offset = 2880*(pos//2880+1)
        if 'NAXIS1' in head:
            break
    n,m = int(head['NAXIS1']),int(head['NAXIS2'])
    if kind.endswith('cat'):
        assert head['XTENSION']=='BINTABLE' and head['EXTNAME'] in ('OBJECTS','PSF_CATALOG')
        cols, spec, nf = {}, '>', 0
        for i in range(1,int(head['TFIELDS'])+1):
            name,form = head[f'TTYPE{i}'],head[f'TFORM{i}']
            spec += form[:-1]+dict(I='h',J='i',E='f',D='d')[form[-1]]
            width = int(form[:-1])
            cols[name] = nf if width==1 else slice(nf,nf+width)
            nf += width
        unpack = struct.Struct(spec)
        assert unpack.size==n
        return head,[{k:v[ix] for k,ix in cols.items()} for v in unpack.iter_unpack(raw[offset:offset+n*m])]
    assert n==m==42 and float(head.get('BSCALE','1'))==1 and float(head.get('BZERO','0'))==0
    return head,struct.unpack_from('>'+str(n*m)+{'-32':'f','16':'h'}[head['BITPIX']],raw,offset)


def dist2(x,y):
    return ((x[0]-y[0])*math.cos(math.radians(x[1])))**2+(x[1]-y[1])**2


def coord(r):
    return float(r['ra']),float(r['dec'])


def unique(point, table, u='ra', v='dec'):
    near = [r for r in table if dist2(point,(r[u],r[v]))<(1/3600)**2]
    return near[0] if len(near)==1 else None


def images(folder, refs, targets):
    meta = {r['expid']:r for r in read(folder/'rapid-meta.csv')}
    frames, chip, images = [],[],[]
    phot, aper, zp, apc = [],[],[],[]
    for i,key in enumerate(KEYS):
        expid = IDS[i]
        m = meta[expid]
        assert (m['filefracday'],m['field'],m['ccdid'],m['qid'])==('20220303'+key,'473','1','2')
        h,p = fits(folder,key,'psfcat')
        ah,a = fits(folder,key,'sexcat')
        sci,pixels = fits(folder,key,'sciimg')
        _,mask = fits(folder,key,'mskimg')
        assert expid==sci['EXPID']==h['EXPID']==ah['EXPID']
        assert ah['FIXAPERS']=='2,3,4,6,10,14'
        phot.append(p)
        aper.append(a)
        zp.append(float(h['MAGZP']))
        apc.append(float(ah['APCOR6']))
        peak = max(pixels)
        index = pixels.index(peak)
        assert abs(index%42-21)<=1 and abs(index//42-21)<=1
        assert peak<float(sci['SATURATE']) and all((v&6141)==0 for v in mask)
        images.append(dict(expid=expid,filefracday=m['filefracday'],utc=m['obsdate'],
                           peak=peak,saturate=sci['SATURATE'],mask_peak=mask[index],
                           seeing=sci['SEEING'],magzp=h['MAGZP'],apcor14=ah['APCOR6']))
    # Comparison across the full quadrant. No binning before the match.
    for a in phot[0]:
        if a['flags'] or not 13.2<=a['mag']+zp[0]<=16.5:
            continue
        b = unique(coord(a),phot[1])
        if not b or b['flags'] or unique(coord(b),phot[0])!=a:
            continue
        m1,m2 = a['mag']+zp[0],b['mag']+zp[1]
        chip.append(dict(x=a['xpos'],y=a['ypos'],dm=m2-m1,id1=a['sourceid'],
                         id2=b['sourceid'],mag1=m1,mag2=m2))
    # The DR24 curve and single-frame extractor results are distinct products.
    obj = [next(r for r in targets if r['expid']==e) for e in IDS]
    subset = [rr.keys() for rr in (refs[e] for e in IDS)]
    items = {oid:[refs[e][oid] for e in IDS] for oid in subset[0]&subset[1]}
    items[obj[0]['oid']] = obj
    for oid,(a,b) in sorted(items.items()):
        p = [unique(coord(a),table) for table in phot]
        q = [unique(coord(a),table,'ALPHAWIN_J2000','DELTAWIN_J2000') for table in aper]
        assert all(t and not t['flags'] for t in p)
        assert all(t and not t['FLAGS'] and not t['IMAFLAGS_ISO'] for t in q)
        m = [t['mag']+zp[i] for i,t in enumerate(p)]
        am = [t['MAG_APER'][5]+zp[i]+apc[i] for i,t in enumerate(q)]
        frames.append(dict(oid=oid,target=int(oid==obj[0]['oid']),x=p[0]['xpos'],y=p[0]['ypos'],
                           dm=D(b['mag'])-D(a['mag']),psf_dm=m[1]-m[0],ap14_dm=am[1]-am[0],
                           mag1=a['mag'],mag2=b['mag'],psf_mag1=m[0],psf_mag2=m[1],
                           ap14_mag1=am[0],ap14_mag2=am[1],
                           sep_arcsec=3600*math.sqrt(dist2(coord(a),coord(obj[0])))))
    assert len(chip)==288 and len(frames)==13
    emit('rapid-frames',frames)
    emit('rapid-chip',chip)
    emit('rapid-images',images)


def groups(targets):
    nights = defaultdict(list)
    for i,t in enumerate(targets):
        nights[int(D(t['mjd'])),t['band']].append(i)
    return {k:v for k,v in sorted(nights.items()) if len(v)>1}


def contrasts(nights):
    return [(night,band,i,j) for (night,band),ids in nights.items()
            for i,j in combinations(ids,2)]


def controls(folder, targets, pairs):
    required = {targets[i]['expid']:targets[i] for item in pairs for i in item[2:]}
    refs = defaultdict(dict)
    if folder:
        matched = set()
        for band in 'gr':
            for r in read(folder/f'rapid-control-{band}.csv'):
                eid = r['expid']
                if eid not in required or r['catflags']!='0':
                    continue
                if tuple(int(r[k],0) for k in ('field','ccdid','qid'))!=(473,1,2):
                    continue
                t = required[eid]
                assert r['filtercode']=='z'+band and t['band']==band and r['exptime']=='30'
                assert D(r['mjd'])==D(t['mjd']) and D(r['magerr'])>0
                if t['oid']==r['oid']:
                    assert t['mag']==r['mag'] and t['magerr']==r['magerr']
                    matched.add(eid)
                    continue
                assert r['oid'] not in refs[eid]
                refs[eid][r['oid']] = dict(band=band,**{k:r[k] for k in CONTROL_KEYS[1:]})
        assert matched==required.keys()
        selected = [refs[e][k] for e in sorted(refs,key=int) for k in sorted(refs[e])]
        emit('rapid-controls',selected)
        images(folder,refs,targets)
    else:
        for row in read(DATA/'rapid-controls.csv'):
            refs[row['expid']][row['oid']] = row
    assert required.keys()==refs.keys()
    return refs


def estimates(pair, targets, refs):
    night,band,i,j = pair
    a,b = targets[i],targets[j]
    u,v = refs[a['expid']],refs[b['expid']]
    ids = sorted(u.keys()&v.keys())
    n = len(ids)
    assert n>=8
    diffs = {k:D(v[k]['mag'])-D(u[k]['mag']) for k in ids}
    near = sorted(ids,key=lambda k:dist2(coord(a),coord(u[k])))[:3]
    bright = [k for k in ids if min(D(u[k]['mag']),D(v[k]['mag']))>=D('13.2')]
    def variance(x,y):
        return D(x['magerr'])**2+D(y['magerr'])**2
    var0 = variance(a,b)
    var = var0+sum(variance(u[k],v[k]) for k in ids)/n**2
    dm = D(b['mag'])-D(a['mag'])
    base = mean(diffs.values())
    residual = dm-base
    sigma,sigma_raw = math.sqrt(var),math.sqrt(var0)
    quality = all(float(t['chi'])<=2 and float(t['airmass'])<=2 and float(t['magzprms'])<=.05 for t in [a,b])
    faint = min(D(a['mag']),D(b['mag']))>D('13.2')
    return dict(band=band,date=EPOCH+timedelta(days=night),first=i,second=j,expid1=a['expid'],
                expid2=b['expid'],seconds=(D(b['hjd'])-D(a['hjd']))*86400,dm=dm,n=n,
                control_mean=float(base),control_median=median(diffs.values()),residual=float(residual),
                sigma_raw=sigma_raw,sigma=sigma,z_raw=abs(float(dm))/sigma_raw,z=abs(float(residual))/sigma,
                control_min=min(diffs.values()),control_max=max(diffs.values()),
                median_residual=dm-median(diffs.values()),
                near3_residual=float(dm-mean(diffs[k] for k in near)),
                faint_control_residual=float(dm-mean(diffs[k] for k in bright)),quality=int(quality),
                faint=int(faint),drop_one_max=float(max(abs(dm-(n*base-d)/(n-1)) for d in diffs.values())))


def sensitivity(rows,jitter):
    count = len(rows)
    critical = NormalDist().inv_cdf(1-.05/(2*count))
    def sigma(r):
        return math.sqrt(r['sigma']**2+2*jitter**2*(1+1/r['n']))
    z0 = max(abs(float(r['dm']))/math.sqrt(r['sigma_raw']**2+2*jitter**2) for r in rows)
    z = max(abs(r['residual'])/sigma(r) for r in rows)
    p0,p = [math.erfc(x/math.sqrt(2)) for x in (z0,z)]
    bound = max(abs(r['residual'])+critical*sigma(r) for r in rows)
    return dict(extra_mag=jitter,raw_z=z0,raw_p=p0,raw_bonf=min(1,count*p0),
                z=z,p=p,bonf=min(1,count*p),critical=critical,upper_mag=bound,upper_ratio=10**(.4*bound))


def chi_tail(q,df):
    """Upper tail by incomplete gamma recurrence, df=1,...,5."""
    t = q/2
    if df==1:
        return math.erfc(math.sqrt(t))
    if df==2:
        return math.exp(-t)
    return chi_tail(q,df-2)+math.exp(-t)*t**(df/2-1)/math.gamma(df/2)


def nightly(nights,targets,refs):
    for (day,band),ids in nights.items():
        group = [targets[i] for i in ids]
        common = sorted(set.intersection(*(set(refs[r['expid']]) for r in group)))
        n,df = len(common),len(group)-1
        assert n>=8 and 1<=df<=5
        raw = [D(t['mag']) for t in group]
        raw_var = [D(t['magerr'])**2 for t in group]
        local,local_var = [],[]
        for t,m,s in zip(group,raw,raw_var):
            row = refs[t['expid']]
            local.append(m-mean(D(row[k]['mag']) for k in common))
            local_var.append(s+sum(D(row[k]['magerr'])**2 for k in common)/n**2)

        def statistic(v,var):
            mu = sum(x/w for x,w in zip(v,var))/sum(1/w for w in var)
            return float(sum((x-mu)**2/w for x,w in zip(v,var)))

        q0,q = statistic(raw,raw_var),statistic(local,local_var)
        yield dict(date=EPOCH+timedelta(days=day),band=band,count=len(group),n=n,df=df,
                   raw_chi2=q0,raw_p=chi_tail(q0,df),chi2=q,p=chi_tail(q,df))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source',type=Path,help='directory for IRSA files, including 8 FITS')
    parser.add_argument('--fetch',action='store_true',help='fetch missing files into --source')
    args = parser.parse_args()
    if args.fetch:
        if args.source is None:
            parser.error('Specify --source for retrieving public ZTF files')
        fetch(args.source)
    src = DATA/'dense-observed.csv'
    assert hashlib.sha256(src.read_bytes()).hexdigest()==INPUT
    targets = read(src)
    nights = groups(targets)
    pairs = contrasts(nights)
    refs = controls(args.source, targets, pairs)
    rows = [estimates(p,targets,refs) for p in pairs]
    errors = [sensitivity(rows,j) for j in EXTRA]
    assert len(rows)==632
    emit('rapid',rows)
    emit('rapid-errors',errors)
    emit('rapid-nights',list(nightly(nights,targets,refs)))
    emit('rapid-sources',[dict(file='rapid-'+k,url=v) for k,v in sources()])
    for band in 'gr':
        group = [r for r in rows if r['band']==band]
        print(band, len(group), 'pairs. Max |z| before and after local correction:',
              max(r['z_raw'] for r in group),max(r['z'] for r in group))
    print('95% conditional simultaneous upper limit (mag)',errors[0]['upper_mag'])


if __name__=='__main__':
    main()
