"""Offline verification of 3C 273 pixel series, clocks and independent TAN projection."""
import csv
import gzip
import hashlib
import math
import struct
from decimal import Decimal as D
from pathlib import Path
from statistics import median

DATA = Path(__file__).resolve().parents[1]/'data'
HASH = {46:'ff69d78476c94084eaa3c8a4ca5f950247b5bba6a7d14f7dd6df76dcdcb016bb',
        91:'5e06011e77674799c5ed95010f0d768e4aaa4cf5b815bff3f2fbbc873ac91706'}
# APERTURE WCS: CRVAL1, CRVAL2, CRPIX1, CRPIX2, and the 2 x 2 CD matrix.
WCS = {46:(187.27954223685,2.057724440255,6.0004974941799,6.0005363257567,
           -.0023418083087977,.0053011290640861,-.0052927014949274,-.0022527160392032),
       91:(187.27427678987,2.0582353641832,6.0006028446068,6.0006801343238,
           -.0022516345005741,.0052846977380025,-.0052993600420939,-.0021240359911542)}


def project(sector):
    ra,dec,x,y,a,b,c,d = WCS[sector]
    da,d0,d1 = map(math.radians,(187.277915-ra,dec,2.052388))
    den = math.sin(d0)*math.sin(d1)+math.cos(d0)*math.cos(d1)*math.cos(da)
    u = math.degrees(math.cos(d1)*math.sin(da)/den)
    v = math.degrees((math.cos(d0)*math.sin(d1)-math.sin(d0)*math.cos(d1)*math.cos(da))/den)
    return x-1+(d*u-b*v)/(a*d-b*c),y-1+(a*v-c*u)/(a*d-b*c)


def read(name):
    with (DATA/name).open() as f:
        return list(csv.DictReader(f))


def check():
    table = read('tess-pixels.csv')
    ref = read('tess.csv')
    assert len(table)==len(ref)==len({r['image_id'] for r in table})==10088
    for r,t in zip(table,ref):
        assert all(r[k]==t[k] for k in ['sector','bjd','hjd','image_id'])
        assert r['sky']==t['quality'] and not int(t['quality'])&49335 and r['quality']=='0'
    for n,used,clean,part in [(46,3264,2589,'-s0046-4-1-'),(91,6824,5648,'-s0091-1-3-')]:
        field = [r for r in table if int(r['sector'])==n]
        assert len(field)==used and sum(r['sky']=='0' for r in field)==clean
        assert all(r['i']==str(i) and part in r['image_id'] and r['image_id'].endswith('_ffic.fits')
                   for i,r in enumerate(field))
        x,y = project(n)
        assert all(abs(x-float(r['x']))<5.1e-9 and abs(y-float(r['y']))<5.1e-9 for r in field)
        for key in ('bjd','hjd','btjd_ffi'):
            assert all(D(a[key])<D(b[key]) for a,b in zip(field,field[1:]))
        shift = [(D(r['bjd'])-2457000-D(r['btjd_ffi']))*86400 for r in field]
        expected = {46:('-4.0356197568','-3.52085033664'),91:('-4.2857504352','-0.55531046016')}
        assert (min(shift),max(shift))==tuple(map(D,expected[n]))
        with gzip.open(DATA/f'tess-pixels-{n}.f32.gz','rb') as f:
            raw = f.read()
        assert hashlib.sha256(raw).hexdigest()==HASH[n] and len(raw)==used*968
        # Struct reads two consecutive 121-pixel planes per record. Check row order
        # by locating the highest point of the median image without a transpose.
        pixels = [[] for _ in range(121)]
        for record in struct.iter_unpack('<242f',raw):
            assert all(map(math.isfinite,record)) and min(record[121:])>0
            for col,v in zip(pixels,record[:121]):
                col.append(v)
        image = list(map(median,pixels))
        assert divmod(image.index(max(image)),11)==(round(y),round(x))
        assert abs(max(image)-{46:723.396,91:453.070}[n])<.0005
        print(n,used,'frames, WCS',round(x,8),round(y,8),'peak',round(max(image),3))
    print('OK: 10,088 paired flux and flux-error images with target-specific timing.')


if __name__=='__main__':
    check()
