"""Rebin NEOWISE-R single-exposure measurements of J020912.02+004719.0."""
import argparse
import csv
from hashlib import sha256
from math import log, sqrt
from pathlib import Path
from statistics import mean, median, stdev

DATA=Path(__file__).resolve().parents[1]/'data'
CUT=58847.
COLS=('ra,dec,mjd,scan_id,frame_num,source_id,w1mpro,w1sigmpro,w1snr,w1rchi2,'
      'w2mpro,w2sigmpro,w2snr,w2rchi2,ph_qual,cc_flags,qual_frame,qi_fact,saa_sep,moon_masked,nb,na')
URL=('https://irsa.ipac.caltech.edu/cgi-bin/Gator/nph-query?catalog=neowiser_p1bs_psd&spatial=Cone'
     '&objstr=32.30011%20%2B0.78862&radius=3&radunits=arcsec&outfmt=1&selcols='+COLS)
FIELDS=COLS.split(',')+['dist']
OFFSETS={'W1':2.699,'W2':3.339}
CASES=('base','full','q10','fit','near','broad','median')


def read(name):
    with (DATA/(name+'.csv')).open() as f:
        return list(csv.DictReader(f))


def write(suffix,rows):
    with (DATA/('j0209-late'+suffix+'.csv')).open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n')
        w.writeheader()
        for r in rows:
            w.writerow({k:format(v,'.14g') if isinstance(v,float) else v for k,v in r.items()})


def parse(text):
    lines=text.splitlines()
    i=next(i for i,h in enumerate(lines) if h.startswith('|'))
    h=lines[i]
    edges=[k for k,v in enumerate(h) if v=='|']
    records=[]
    for l in lines[i+4:]:
        if not l.strip():
            continue
        raw={h[a+1:b].strip():l[a:b].strip() for a,b in zip(edges,edges[1:])}
        records.append({name:raw[name] for name in FIELDS})
    return records


def select(r,case):
    if float(r['mjd'])>CUT and not r['late'] and case!='full':
        return False
    if (r['cc_flags']!='0000' or r['moon_masked']!='00' or int(r['qual_frame'])<=0
        or float(r['qi_fact'])<=0 or float(r['saa_sep'])<=5 or int(r['nb'])!=1 or int(r['na'])!=0):
        return False
    if case!='broad' and not all(x in 'AB' for x in r['ph_qual']):
        return False
    if case=='q10' and int(r['qual_frame'])!=10:
        return False
    if case=='near' and float(r['dist'])>1:
        return False
    if case=='fit' and max(float(r['w1rchi2']),float(r['w2rchi2']))>=2:
        return False
    return True


def summary(rows,i,band,case):
    p=band.lower()
    vals=[3631000*10**(-.4*(float(r[p+'mpro'])+OFFSETS[band])) for r in rows]
    sig=[.4*log(10)*v*float(r[p+'sigmpro']) for r,v in zip(rows,vals)]
    n=len(rows)
    assert n>=5
    stat=sqrt(sum(x*x for x in sig))/n
    scatter=stdev(vals)/sqrt(n)
    return dict(epoch=i,band=band,mjd=mean(float(r['mjd']) for r in rows),
                flux=(median if case=='median' else mean)(vals),err=max(stat,scatter),n=n,
                late=rows[0]['late'],stat=stat,scatter=scatter)


def build(source):
    if source=='--fetch':
        from urllib.request import urlopen
        with urlopen(URL,timeout=120) as f:
            rows=parse(f.read().decode('ascii'))
    elif source:
        rows=parse(Path(source).read_text())
    else:
        rows=[{k:r[k] for k in FIELDS} for r in read('j0209-late-frames')]
    rows.sort(key=lambda r:(float(r['mjd']),r['source_id']))
    assert len(rows)==len(set((r['scan_id'],r['frame_num']) for r in rows))==278
    digest=sha256(''.join(','.join(r[k] for k in FIELDS)+'\n' for r in rows).encode()).hexdigest()
    if digest!='06cad0d35300ac8221a3b4542358e8d6e36bb1822f207ed2989a7e730ad14ddd':
        raise ValueError('NEOWISE table changed, check column values before rebinning. / '+digest)
    print('sha256',digest)
    epochs=[]
    for r in rows:
        t=float(r['mjd'])
        if not epochs or t-float(epochs[-1][-1]['mjd'])>30:
            epochs.append([])
        epochs[-1].append(r)
        r.update(epoch=len(epochs),late=int(float(epochs[-1][0]['mjd'])>CUT))
        r.update(keep=int(select(r,'base')))
    assert len(epochs)==22
    primary,sensitivity=[],[]
    for i,ep in enumerate(epochs,1):
        for b in OFFSETS:
            for case in CASES:
                kept=[r for r in ep if select(r,case)]
                rec=summary(kept,i,b,case)
                if case=='base':
                    primary.append(rec)
                    ref=rec['flux']
                else:
                    sensitivity.append(dict(epoch=i,band=b,case=case,n=rec['n'],late=rec['late'],
                                            mjd=rec['mjd'],flux=rec['flux'],diff=rec['flux']-ref))
    overlap=[]
    for m in read('echo-six-flux'):
        if m['id']!='1716222' or float(m['mjd'])<56000:
            continue
        r,=[d for d in primary if d['band']==m['band'] and abs(d['mjd']-float(m['mjd']))<10]
        overlap.append(dict(epoch=r['epoch'],band=r['band'],mjd=r['mjd'],mandal_mjd=m['mjd'],
                            flux=r['flux'],raw=m['raw'],diff=r['flux']-float(m['raw'])))
    assert len(overlap)==25
    if source:
        write('-frames',rows)
    write('',primary)
    write('-sensitivity',sensitivity)
    write('-overlap',overlap)
    print('Retained',sum(r['keep'] for r in rows),'late',sum(r['keep']*r['late'] for r in rows))
    for b in OFFSETS:
        o=[r['diff'] for r in overlap if r['band']==b]
        print(b,'difference from Mandal, median and max abs',median(o),max(map(abs,o)))
        for case in CASES[1:]:
            delta=[abs(r['diff']) for r in sensitivity if r['case']==case and r['band']==b and r['late']]
            print(b,case,'late max abs deviation',max(delta))


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--fetch',action='store_true')
    parser.add_argument('archive',nargs='?')
    args=parser.parse_args()
    build('--fetch' if args.fetch else args.archive)
