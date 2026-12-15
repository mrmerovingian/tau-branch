"""Calibrated MAST TESSCut pixels at the specific timestamps used for 3C 273."""
import argparse
import csv
import gzip
import hashlib
import io
from pathlib import Path
from subprocess import run
from zipfile import ZipFile

DATA = Path(__file__).resolve().parents[1]/'data'
URL = ('https://mast.stsci.edu/tesscut/api/v0.1/astrocut?'
       'ra=187.277915&dec=2.052388&x=11&y=11&units=px&sector=')
COUNTS = {46:(4,1,3707,3508,3264),91:(1,3,9983,6824,6824)}
SCIENCE = {46:'8fcbc9c0c7caedd615bc69a469afd876b72a3e829dab0122d5c29803daa349e3',
           91:'6c0fc3cda8cc4825b59dae13c017695f8d7035d94a21262ccca9e94bb44be0ac'}
SAVED = {46:'ff69d78476c94084eaa3c8a4ca5f950247b5bba6a7d14f7dd6df76dcdcb016bb',
         91:'5e06011e77674799c5ed95010f0d768e4aaa4cf5b815bff3f2fbbc873ac91706'}
ALL_URL = ('https://asassn-v3.ifa.hawaii.edu/v3/tess/sources/4021762621188215918/'
           'lc?sectors=46,91&quality=all&format=csv')


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def obtain(path,url,fetch):
    if fetch and not path.exists():
        path.parent.mkdir(parents=True,exist_ok=True)
        run(['curl','-fsSL','--proto','=https','--retry','1','--max-time','240',
             '--output',str(path),url],check=True)


def cutout(source,sector,fetch):
    from astropy.io import fits
    path = source/f'longitude-cut{sector}.zip'
    obtain(path,URL+str(sector),fetch)
    with ZipFile(path) as z:
        name, = z.namelist()
        raw = z.read(name)
    print(name,'FITS',hashlib.sha256(raw).hexdigest())
    return fits.open(io.BytesIO(raw),memmap=False)


def extract(hdus,n,targets):
    import numpy as np
    from astropy.wcs import WCS
    h,v = hdus['PIXELS'].header,hdus['PIXELS'].data
    a,b,total,good,used = COUNTS[n]
    assert (h['SECTOR'],h['CAMERA'],h['CCD'])==(n,a,b)
    assert (h['RA_OBJ'],h['DEC_OBJ'])==(187.277915,2.052388)
    assert (h['TIMESYS'],h['BJDREFI'],h['BJDREFF'],h['TIMEPIXR'])==('TDB',2457000,0,.5)
    assert h['TUNIT5']==h['TUNIT6']=='e-/s' and not h['BACKAPP']
    assert v['FLUX'].shape==v['FLUX_ERR'].shape==(total,11,11)
    assert sum(v['QUALITY']==0)==good and len(targets)==used
    # Do not use the ZIP checksum for verification: the container is regenerated.
    check = hashlib.sha256()
    for k,t in [('FFI_FILE','S38'),('TIME','<f8'),('QUALITY','<i4'),('FLUX','<f4'),('FLUX_ERR','<f4')]:
        check.update(v[k].astype(t).tobytes())
    assert check.hexdigest()==SCIENCE[n],f'Unexpected sector {n} science content'
    # The 38-character TESSCut field truncates only the common suffix "c.fits".
    ids = {name+'c.fits':j for j,name in enumerate(v['FFI_FILE'])}
    assert len(ids)==total
    idx = [ids[r['image_id']] for r in targets]
    assert idx==sorted(set(idx)) and not np.any(v['QUALITY'][idx])
    assert all(int(r['quality'])&49335==0 for r in targets)
    x,y = WCS(hdus['APERTURE'].header).all_world2pix([[h['RA_OBJ'],h['DEC_OBJ']]],0)[0]
    data = np.stack([v['FLUX'][idx],v['FLUX_ERR'][idx]],axis=1).astype('<f4')
    assert np.all(np.isfinite(data)) and np.all(data[:,1]>0)
    assert np.unravel_index(np.median(data[:,0],axis=0).argmax(),(11,11))==(round(y),round(x))
    records = []
    for i,(j,r) in enumerate(zip(idx,targets)):
        records.append(dict(sector=str(n),i=str(i),image_id=r['image_id'],bjd=r['bjd'],hjd=r['hjd'],
                            x=f'{x:.8f}',y=f'{y:.8f}',quality=str(v['QUALITY'][j]),sky=r['quality'],
                            btjd_ffi=str(float(v['TIME'][j]))))
    return records,data.tobytes()


def audit(folder,fetch,targets):
    import numpy as np
    path = folder/'longitude-tess-all.csv'
    obtain(path,ALL_URL,fetch)
    lines = [x for x in path.read_bytes().splitlines() if not x.startswith(b'#')]
    assert hashlib.sha256(b'\n'.join(lines)).hexdigest()==(
        '07ab2fa3dc6e648e14531f3ce9f3999eda1b9f66961251fb3f14e2451de47b27')
    rows = {r['image_id']:r for r in csv.DictReader(x.decode() for x in lines)}
    keys = {r['image_id'] for r in targets}
    assert len(rows)==13383 and keys=={s for s,r in rows.items() if not int(r['quality'])&49335}
    for t in targets:
        assert all(t[k]==rows[t['image_id']][k] for k in ('sector','quality','bjd','flux','flux_err'))
    for n in COUNTS:
        with cutout(folder,n,False) as h:
            v = h['PIXELS'].data
            lookup = {s+'c.fits':j for j,s in enumerate(v['FFI_FILE'])}
            field = {s for s,r in rows.items() if int(r['sector'])==n}
            assert field=={s for s,i in lookup.items() if v['QUALITY'][i] in (0,2048)}
            rejected = field-keys
            assert all(int(rows[s]['quality'])&16 for s in rejected)
            assert {int(v['QUALITY'][lookup[s]]) for s in rejected}==({0} if n==46 else {2048})
            for label,group in [('kept',field&keys),('excluded',rejected)]:
                values = v['FLUX'][[lookup[s] for s in group]]
                print(n,label,len(group),'median frame level',float(np.median(np.median(values,axis=(1,2)))))


def build(folder=None,fetch=False,check_all=False):
    source = read(DATA/'tess.csv')
    if check_all:
        # Audit is performed after loading the corresponding TESSCut files below.
        assert folder
    out = DATA/'tess-pixels.csv'
    stored = read(out) if out.exists() else []
    all_rows = []
    for n in COUNTS:
        path = DATA/f'tess-pixels-{n}.f32.gz'
        target = [r for r in source if int(r['sector'])==n]
        if folder:
            with cutout(folder,n,fetch) as h:
                records,raw = extract(h,n,target)
        else:
            records = [r for r in stored if int(r['sector'])==n]
            raw = gzip.decompress(path.read_bytes())
        assert hashlib.sha256(raw).hexdigest()==SAVED[n]
        assert len(raw)==len(records)*2*121*4 and len(records)==len(target)==COUNTS[n][-1]
        for i,(v,r) in enumerate(zip(records,target)):
            assert all(v[k]==r[k] for k in ('sector','image_id','bjd','hjd'))
            assert (v['i'],v['quality'],v['sky'])==(str(i),'0',r['quality'])
        if not path.exists():
            path.write_bytes(gzip.compress(raw,compresslevel=6,mtime=0))
        elif folder:
            assert gzip.decompress(path.read_bytes())==raw
        print(n,len(records),'frames,',path.stat().st_size,'bytes')
        all_rows.extend(records)
    if out.exists():
        assert all_rows==stored
    else:
        with out.open('w',newline='') as f:
            w = csv.DictWriter(f,fieldnames=all_rows[0],lineterminator='\n')
            w.writeheader()
            w.writerows(all_rows)
    if check_all:
        audit(folder,fetch,source)


if __name__=='__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--source',type=Path)
    cli.add_argument('--fetch',action='store_true')
    cli.add_argument('--audit',action='store_true',help='also check Sky Patrol quality=all')
    args = cli.parse_args()
    if (args.fetch or args.audit) and not args.source:
        cli.error('--fetch and --audit require --source')
    build(args.source,args.fetch,args.audit)
