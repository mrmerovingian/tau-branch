"""Independent archive and time-overlap checks for 3C 273 and the stellar controls."""
import argparse
import csv
import hashlib
import re
import struct
import tarfile
from collections import Counter
from fractions import Fraction as F
from pathlib import Path
from statistics import median

DATA = Path(__file__).resolve().parents[1]/'data'


def read(name):
    with (DATA/(name+'.csv')).open() as f:
        return list(csv.DictReader(f))


def seconds(t):
    a,b,c = t.split(':')
    return int(a)*3600+int(b)*60+F(c)


def local():
    obs = {r['idx']:r for r in read('stokes-flux')}
    rows = read('standards')
    assert len(obs)==len(rows)==298 and {r['idx'] for r in rows}==obs.keys()
    dates = {r['date'] for r in rows}
    assert len(dates)==290 and len({r['run'] for r in rows})==90
    assert Counter(r['telescope'] for r in rows)=={'Bok':136,'Kuiper':162}
    assert {r['idx']:r['flag'] for r in rows if r['flag']}=={
        '248':'smoke','286':'smoke','287':'smoke','384':'order2'}
    assert {r['idx'] for r in rows if r['comp_star']!='C'}=={'3','5'}
    assert sum(r['v_ut']==r['r_ut'] for r in rows)==289
    assert {r['idx'] for r in rows if max(abs(int(r[j])) for j in ['v_seconds','r_seconds'])>900}=={
        '3','208','215'}
    for r in rows:
        assert all(obs[r['idx']][j]==r[j] for j in ['date','cycle','ut','airmass','aperture'])
        assert r['instrument']=='UA/STSCI SPECTROPOLARIMETER'
        assert r['slit_arcsec']=={'3':'4.1','4':'5.1','5':'7.6','6':'12.7'}[r['aperture']]
        for b in ['v','r']:
            assert seconds(r[b+'_ut'])-seconds(r['ut'])==int(r[b+'_seconds'])
    for run,ids,scope,slit in [('8',range(26,31),'Bok','5.1'),('62',range(249,253),'Kuiper','7.6')]:
        block = [r for r in rows if r['run']==run]
        assert [int(r['idx']) for r in block]==list(ids)
        assert all(r['telescope']==scope and r['slit_arcsec']==slit for r in block)
    audit = read('standards-audit')
    assert len(audit)==10
    totals = [sum(int(r[k]) for r in audit) for k in list(audit[0])[1:]]
    assert totals==[13221,13221,4717,7596,5,299,389,17,4,1,1,0]
    controls = read('standards-control')
    assert Counter(r['star'] for r in controls)=={'BD+284211':243,'G191B2B':146}
    assert all(int(r['same_date'])==(r['date'] in dates) for r in controls)
    assert len({r['run'] for r in controls}-{''})==71
    assert len({r['date'] for r in controls}&dates)==140
    assert sum(r['run']=='62' and r['same_date']=='1' for r in controls)==4
    for name,spread in [('BD+284211',[2941,1169]),('G191B2B',[1459,2119])]:
        for comp,expected in zip(('q','u'),spread):
            m = [median(F(r[comp]) for r in controls if r['star']==name and r['cycle']==str(c))
                 for c in range(2,10)]
            assert round((max(m)-min(m))*10**7)==expected
    stars = read('standards-colour')
    for row in stars:
        assert F(row['dv'])-F(row['dr'])==F(row['colour'])
    gaps = [sum((1 if r['star']=='C' else -1)*F(r['colour']) for r in stars if r['date']==d)
            for d in ['2008-12-03','2008-12-28']]
    assert gaps==[F(-163,1000),F(-170,1000)]
    print('OK: 298 dates/indices, 90 runs, 4 exposure flags, 389 stellar pairs, two colour comparisons')


def verify_control(payload,record,comp):
    header = {}
    for pos in range(0,len(payload),80):
        card = payload[pos:pos+80].decode('ascii')
        if card[:8]=='END     ':
            break
        if card[8:10]=='= ':
            value = card[10:].lstrip()
            header[card[:8].strip()] = (value.split("'")[1].strip() if value.startswith("'")
                                        else value.partition('/')[0].strip())
    assert header['OBJECT'].replace(' ','')==record['star'] and header['DATE-OBS']==record['date']
    assert header['UT']==record[comp+'_ut'] and header['BITPIX']=='-32'
    n = int(header['NAXIS1'])
    data = struct.unpack_from('>'+str(n)+'f',payload,(pos//2880+1)*2880)
    start,step,pixel = (F(header[key]) for key in ['CRVAL1','CD1_1','CRPIX1'])
    # Derive half-open pixel indices analytically with rational wavelength limits.
    def first(w):
        return ((w-start)/step+pixel).__ceil__()-1
    values = sorted(data[first(5000):first(7000)])
    m = len(values)
    assert (values[(m-1)//2]+values[m//2])/2 == float(record[comp])


def external(folder):
    records = {}
    for r in read('standards-control'):
        for comp in 'qu':
            filename = r['base']+'.'+comp+'_'+r['date'][2:].replace('-','')+'.fits'
            records[r['cycle'],filename]=(r,comp)
    assert len(records)==778
    for item in read('standards-sources'):
        key = item['key']
        path = folder/('standards-'+key+('.tar.gz' if key.startswith('ALL') else '.html'))
        assert hashlib.sha256(path.read_bytes()).hexdigest()==item['sha256']
        if not key.startswith('ALL'):
            continue
        flux = 0
        with tarfile.open(path) as arc:
            for member in arc:
                if not member.isfile():
                    continue
                name = Path(member.name).name
                if re.search(r'\.spec_\d{6}(\.imh)?\.fits$',name):
                    assert not name.lower().startswith(('g191','hd','bd+','nicol','hiltner','vicyg'))
                    flux+=1
                rec = records.pop((key[3:],name),None)
                if rec:
                    verify_control(arc.extractfile(member).read(),*rec)
        tally = read('standards-audit')[int(key[3:])-1]
        assert flux==int(tally['fc.spec'])+int(tally['spec'])
    assert not records
    print('OK: public source digests, 12313 flux names, 778 stellar FITS medians')


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source',type=Path)
    args = parser.parse_args()
    local()
    if args.source:
        external(args.source)
