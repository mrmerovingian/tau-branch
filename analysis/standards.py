"""Steward 3C 273: map UT campaigns, comparison photometry and flux warnings."""
import argparse
import csv
import re
import sys
import tarfile
from collections import Counter, defaultdict
from datetime import date, timedelta
from decimal import Decimal
from hashlib import sha256
from html import unescape
from math import isfinite
from pathlib import Path
from statistics import median

sys.dont_write_bytecode = True
if __package__:
    sys.path.insert(0,str(Path(__file__).resolve().parent))
from continuum import selected
from stokes_spectra import spectrum

DATA = Path(__file__).resolve().parents[1] / 'data'
BASE = 'https://james.as.arizona.edu/~psmith/Fermi/'
INSTRUMENT = 'UA/STSCI SPECTROPOLARIMETER'
SLIT = {'3': '4.1', '4': '5.1', '5': '7.6', '6': '12.7'}
MONTHS = 'jan feb mar apr may jun jul aug sep oct nov dec'.split()
FIELDS = ('idx cycle date ut run telescope instrument aperture slit_arcsec airmass '
          'comp_star flag fits_ut exptime v_ut r_ut v_seconds r_seconds '
          'dv_mag dr_mag dv_err dr_err').split()


def table(name):
    with (DATA/(name+'.csv')).open() as src:
        return list(csv.DictReader(src))


def write(name, header, rows):
    with (DATA/(name+'.csv')).open('w', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=header, lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)


def file(folder, key):
    return folder/('standards-'+key+('.tar.gz' if key.startswith('ALL') else '.html'))


def when(year, md):
    return date(int(year), MONTHS.index(md[:3])+1, int(md[3:]))


def campaigns(folder):
    result = {}
    for cycle in range(1,11):
        page = file(folder, f'campaign{cycle}').read_text(encoding='latin-1')
        for line in page.splitlines():
            if not line.startswith('<li>Run'):
                continue
            num = re.search(r'Runs? ([\d.]+)', line)[1]
            if num in {'30.7','71.5','75','76','86'}:
                # Mixed telescopes or MMT only. No selected 3C 273 fc spectrum.
                continue
            m = re.search(r'Objects/(20\d\d)([a-z]{3}\d\d)_(20\d\d)?([a-z]{3}\d\d)\.html', line)
            a,b = when(m[1],m[2]), when(m[3] or m[1],m[4])
            assert a <= b <= a + timedelta(days=30)
            scope = re.search(r'(Bok|Kuiper) Telescope', line)[1]
            while a <= b:
                # The combined May 2012 log distinguishes two runs in the calendar.
                run = '39' if num == '38.9' and a.day >= 22 else num
                key = str(cycle), a.isoformat()
                assert key not in result
                result[key] = run, scope
                a += timedelta(days=1)
    return result


def warning(day, run):
    if (run == '61' and '2014-05-26' <= day <= '2014-05-27' or
            run == '73' and '2015-06-18' <= day <= '2015-06-22'):
        return 'smoke'
    return 'order2' if run == '110.9' else ''


def clock(ut):
    h,m,s = map(int, ut.split(':'))
    return 3600*h+60*m+s


def photometry(folder, kind):
    result = defaultdict(list)
    for cycle in range(1,11):
        page = file(folder, kind+str(cycle)).read_text(encoding='latin-1')
        for tr in re.findall(r'<tr\b[^>]*>(.*?)</tr>',page,re.I|re.S):
            row = [unescape(re.sub('<[^>]*>', '', td)).strip()
                   for td in re.findall(r'<td\b[^>]*>(.*?)</td>',tr,re.I|re.S)]
            if not row or row[0].upper().replace(' ','') != '3C273':
                continue
            assert len(row) == 9 and row[4] in {'C','D'}
            result[str(cycle),row[1]].append(row)
    return result


def build(folder):
    calendar = campaigns(folder)
    vt,rt = photometry(folder,'phot'),photometry(folder,'Rcycle')
    data = []
    for obs,h,_ in selected():
        key = obs['cycle'], obs['date']
        run, scope = calendar[key]
        day,ut = obs['date'],obs['ut']
        assert h['INSTRUME'] == INSTRUMENT and h['APERTURE'] == obs['aperture']
        assert h['DATE-OBS'] == day and h['AIRMASS'].rstrip('0').rstrip('.') == obs['airmass']
        # The comparison star C has a record for every selected date.
        def nearest(records):
            return min((r for r in records[key] if r[4]=='C'), key=lambda r: abs(clock(r[2])-clock(ut)))
        v,r = nearest(vt),nearest(rt)
        comp = '+'.join(sorted({item[4] for item in vt[key]}))
        fields = (obs['idx'], *key, ut, run, scope, INSTRUMENT, obs['aperture'],
                  SLIT[obs['aperture']], obs['airmass'], comp, warning(day,run),
                  h['UT'],h['EXPTIME'],v[2],r[2],clock(v[2])-clock(ut),clock(r[2])-clock(ut),
                  v[5],r[5],v[6],r[6])
        data.append(dict(zip(FIELDS,fields,strict=True)))
    return sorted(data,key=lambda r:int(r['idx']))


def source_map():
    for c in range(1,11):
        yield f'campaign{c}', f'OLDruns_cycle{c}.html'
        suffix = f'_{c}' if c != 1 else ''
        yield f'phot{c}', f'DATA/Objects/3c273_phot{suffix}.html'
        yield f'Rcycle{c}', f'DATA/Objects/Rphot_Cycle{c}.html'
        yield f'spec{c}', f'DATA/specdata_cycle{c}.html'
        yield f'ALL{c}', f'DATA/Spectra/ALL_Cycle{c}_spectra.tar.gz'
    for note in ['SpecNOTE','SpecNOTE2','SpecNOTE3']:
        yield note, 'DATA/'+note+'.html'
    for note in ['obs_note1','obs_note82','obs_note103','obs_note109','obs_note112']:
        yield note, note+'.html'
    yield 'comptable', 'DATA/comp_table.html'
    for label in ['apr26','apr27','apr29','apr30','may01','14jun19','14jun21','14jun23','14jun25']:
        yield label, 'weather/'+label+'.html'


def sources(folder, fetch):
    manifest = table('standards-sources')
    assert [(r['key'],r['url']) for r in manifest] == [(k,BASE+v) for k,v in source_map()]
    for row in manifest:
        path = file(folder,row['key'])
        if fetch and not path.exists():
            from subprocess import run
            from time import sleep
            path.parent.mkdir(parents=True, exist_ok=True)
            # The public cycle archives are sometimes interrupted during transfer.
            for attempt in range(3):
                proc = run(['curl','--fail','--location','--silent','--show-error',
                            '--proto','=https','--max-time','150','--continue-at','-',
                            '--output',str(path),row['url']])
                sleep(.5)
                if proc.returncode == 0:
                    break
            proc.check_returncode()
        raw = path.read_bytes()
        if len(raw) != int(row['bytes']) or sha256(raw).hexdigest() != row['sha256']:
            raise ValueError('Check source version: '+row['url'])
    for c in range(1,11):
        assert f'Spectra/ALL_Cycle{c}_spectra.tar.gz' in file(folder,f'spec{c}').read_text(encoding='latin-1')


def colours(folder):
    v,r = photometry(folder,'phot'),photometry(folder,'Rcycle')
    out = []
    for key, values in v.items():
        if {s[4] for s in values} != {'C','D'}:
            continue
        for x in values:
            matches = [z for z in r[key] if z[2]==x[2] and z[4]==x[4]]
            if matches:
                y, = matches
                out.append(dict(cycle=key[0],date=key[1],ut=x[2],star=x[4],dv=x[5],dr=y[5],
                                dv_err=x[6],dr_err=y[6],colour=str(Decimal(x[5])-Decimal(y[5]))))
    assert len(out)==4
    write('standards-colour',out[0].keys(),out)


def twin(components, night, star):
    assert set(components)=={'q','u'}
    if any(item is None for item in components.values()):
        return 'dispersion'
    headers = [val[0] for val in components.values()]
    if any(h['OBJECT'].upper().replace(' ','') != star for h in headers):
        return 'object'
    if any(h['DATE-OBS'] != night for h in headers):
        return 'date'
    if len({h['APERTURE'] for h in headers}) != 1:
        return 'slit'
    times = [clock(h['UT'].split('.')[0]) for h in headers]
    if max(times)-min(times)>1800:
        return 'time'
    for h in headers:
        assert h['INSTRUME']==INSTRUMENT and 'BUNIT' not in h
    return ''


def star_pairs(folder, cycle, count, local):
    pattern = r'(.+?)\.(fc\.spec|spec|q|u)_(\d{6})(?:\.imh)?\.fits'
    objects = defaultdict(dict)
    with tarfile.open(file(folder,f'ALL{cycle}')) as tar:
        for m in tar:
            if not m.isfile():
                continue
            name = Path(m.name).name
            base,kind,day = re.fullmatch(pattern,name).groups()
            count[kind]+=1
            raw = tar.extractfile(m).read()
            star = re.fullmatch(r'(bd\+28_4211|g191b2b)(?:_\d+)*',base,re.I)
            if kind.endswith('spec'):
                # Include anomalous AGN filenames with a comparison-star OBJECT.
                key = re.search(rb'OBJECT  =\s*\'([^\']*)',raw[:5760])
                obj = key[1].decode('ascii').replace(' ','').upper() if key else ''
                if obj.startswith('STAR'):
                    count['conflict']+=1
                assert not star and not obj.startswith(('BD+','HD','G191','HILTNER','VICYG'))
                if (cycle,name) in local:
                    assert local.pop((cycle,name))==sha256(raw).hexdigest()
                    count['matched']+=1
                continue
            if star:
                norm = star[1].upper().replace('_','')
                assert kind in ['q','u']
                block = objects[day,norm,base]
                assert kind not in block
                # Keep the ~4 A sampling used for 3C 273. Log other dispersions separately.
                delta = float(re.search(rb'CDELT1  =\s*([0-9.]+)',raw[:5760])[1])
                block[kind] = spectrum(raw) if 3.99 < delta < 4.01 else None
    return objects


def audit(folder, targets):
    local = {}
    for c in range(1,11):
        archive = '3c273'+(f'_{c}' if c!=1 else '')+'.tar.gz'
        with tarfile.open(DATA/'steward'/archive) as tar:
            for m in tar:
                if m.isfile() and '.fc.spec_' in m.name:
                    local[c,Path(m.name).name] = sha256(tar.extractfile(m).read()).hexdigest()
    nights = {r['date']:r['run'] for r in targets}
    calendar = campaigns(folder)
    audit_rows, stars = [],[]
    for c in range(1,11):
        count = Counter()
        objects = star_pairs(folder,c,count,local)
        for (day,star,base), components in sorted(objects.items()):
            night = '20'+day[:2]+'-'+day[2:4]+'-'+day[4:]
            reason = twin(components,night,star)
            if reason:
                count[reason]+=1
                continue
            run = calendar.get((str(c),night),('',''))[0]
            if run not in nights.values():
                run = ''  # only associate controls with runs represented by 3C 273
            result = dict(cycle=c,date=night,base=base,star=star,run=run,same_date=int(night in nights))
            for k in ['q','u']:
                h,x,y = components[k]
                pixels = [v for t,v in zip(x,y) if 5000<=t<7000]
                assert len(pixels) in (499,500,501) and all(isfinite(v) for v in pixels)
                result[k+'_ut'] = h['UT']
                result[k] = str(median(pixels))
            count['accepted']+=1
            stars.append(result)
        audit_rows.append(dict(cycle=c,**{k:count[k] for k in (
            'q','u','spec','fc.spec','conflict','matched','accepted','dispersion','object','date','time','slit')}))
    assert set(local) == {(7,'3c273.fc.spec_150715.fits'),(7,'3c273.fc.spec_150720.fits')}
    write('standards-audit',audit_rows[0].keys(),audit_rows)
    write('standards-control',stars[0].keys(),stars)
    print(len(stars),'paired stellar polarimetry measurements')


def verify_local():
    rows = table('standards')
    table_by_id = {r['idx']:r for r in rows}
    assert len(rows)==len(table_by_id)==298
    for source,h,_ in selected():
        ref = table_by_id.pop(source['idx'])
        for name in ('cycle','date','ut','aperture','airmass'):
            assert source[name]==ref[name]
        for k in ['INSTRUME','EXPTIME','UT']:
            assert ref[{'INSTRUME':'instrument','EXPTIME':'exptime','UT':'fits_ut'}[k]]==h[k]
        assert ref['flag']==warning(ref['date'],ref['run'])
    assert not table_by_id
    print(len(rows),'spectra',len({r['run'] for r in rows}),'runs',Counter(r['telescope'] for r in rows))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source', type=Path, help='directory for pinned public Steward files')
    parser.add_argument('--fetch',action='store_true',help='download missing source files (~140 MB)')
    args = parser.parse_args()
    if args.fetch and not args.source:
        parser.error('Specify a --source directory for external files')
    if args.source:
        sources(args.source,args.fetch)
        rows = build(args.source)
        audit(args.source,rows)
        colours(args.source)
        write('standards', FIELDS, rows)
    verify_local()
