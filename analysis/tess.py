"""Phase-uniform daily step test on TESS Sky Patrol photometry of 3C 273.

To rebuild the HJD column use --source with the pinned CSV (requires astropy).
No third-party dependency when using the bundled observations.
"""
from pathlib import Path
from decimal import Decimal
from math import fsum, ceil
from bisect import bisect_left,bisect_right
import csv
import hashlib
import argparse

DATA=Path(__file__).resolve().parents[1]/'data'
RELEASE='tess-t468-c57d2a21caf6'
OBJECT='4021762621188215918'
URL=('https://asassn-v3.ifa.hawaii.edu/v3/tess/sources/'+OBJECT+
     '/lc?sectors=46,91&quality=default&format=csv&release='+RELEASE)
WIDTH=300
HALF=43200
RULES={46:(420,2),91:(220,5)}


def store(name,columns,rows):
    with (DATA/(name+'.csv')).open('w',newline='') as f:
        writer=csv.writer(f,lineterminator='\n')
        writer.writerow(columns.split())
        writer.writerows(rows)


def convert(path):
    if __package__:
        from .longitude import hjd_utc
    else:
        from longitude import hjd_utc
    body=path.read_bytes()
    rows=b''.join(s for s in body.splitlines(keepends=True) if not s.startswith(b'#'))
    expected='dce7375c99b840cee47aeb28b97d421aa0f05e131f25a8edf4e37ba42cd95254'
    if hashlib.sha256(rows).hexdigest()!=expected:
        raise ValueError('TESS source rows differ from the archived release')
    lines=body.decode().splitlines()
    assert all('# '+k+': '+v in lines for k,v in [('source_id',OBJECT),('release_id',RELEASE),
                                                   ('quality','default'),('quality_mask_applied','49335')])
    source=list(csv.DictReader(s for s in lines if not s.startswith('#')))
    assert len(source)==10088==len({r['image_id'] for r in source})
    hjds=hjd_utc([r['bjd'] for r in source])
    rows=[]
    for r,hjd in zip(source,hjds):
        assert int(r['quality']) & 49335 == 0
        assert (r['valid'],r['detected'],r['mag_is_limit'])==('1','1','0')
        assert float(r['flux'])>0 and float(r['flux_err'])>0
        rows.append((r['sector'],r['quality'],r['bjd'],f'{hjd:.10f}',r['flux'],r['flux_err'],
                     r['calibration_err_mag'],r['image_id']))
    store('tess','sector quality bjd hjd flux flux_err calibration_err_mag image_id',rows)


def arrays(rows,sector,mask):
    selected=[r for r in rows if int(r['sector'])==sector and (mask=='default' or int(r['quality'])==0)]
    data=sorted((float((Decimal(r['hjd'])-2458000)*86400),float(r['flux'])) for r in selected)
    return list(zip(*data))


def jumps(t,f,sector,i):
    guard,n=RULES[sector]
    def mean(left,right):
        a,b=bisect_left(t,left),bisect_right(t,right)
        if b-a>=n:
            return fsum(f[a:b])/(b-a)
    for j in range(int(t[0]//HALF)-3,int(t[-1]//HALF)+2):
        b=i*WIDTH+j*HALF
        before=mean(b-1800,b-guard)
        after=mean(b+WIDTH+guard,b+WIDTH+1800)
        if before and after:
            yield (after/before if j%2==0 else before/after)


def limits(rows):
    for sector in RULES:
        for mask in ('zero','default'):
            t,f=arrays(rows,sector,mask)
            for i in range(2*HALF//WIDTH):
                q=sorted(jumps(t,f,sector,i))
                n=len(q)
                assert n>0
                m=ceil(.75*n)
                yield (sector,mask,i,n,q[m-1],q[n-m],
                       *(sum(1/k<=r<=k for r in q) for k in (1.01,1.02)))


def summary(results):
    for mask in ('zero','default'):
        parts=[]
        for sector in RULES:
            r=[v for v in results if v[1]==mask and v[0]==sector]
            print(mask,sector,'pairs',min(w[3] for w in r),max(w[3] for w in r),
                  'min fractions',*[round(min(w[j]/w[3] for w in r),5) for j in (-2,-1)],
                  'max hi',max(w[5] for w in r))
            parts.append(r)
        idx=max(range(288),key=lambda i:min(a[i][5] for a in parts))
        u=min(a[idx][5] for a in parts)
        print('joint max hi',u,'at cell',idx,'limits %',*[ceil(10000*(j*u-1))/100 for j in (1.01,1.02)])


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source',type=Path)
    args=parser.parse_args()
    if args.source:
        convert(args.source)
    with (DATA/'tess.csv').open() as f:
        results=list(limits(list(csv.DictReader(f))))
    store('tess-limits','sector mask i pairs lo hi within1 within2',results)
    summary(results)
