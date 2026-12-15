"""AllWISE selected comparison sources on the same NEOWISE-R frames as J0209."""
import argparse
from collections import defaultdict
from csv import DictWriter
from hashlib import sha256
from math import asin, cos, radians, degrees, sin, sqrt
from pathlib import Path
from statistics import median
from urllib.request import urlopen

from j0209_late import DATA, URL, parse, read

FIELD=('https://irsa.ipac.caltech.edu/cgi-bin/Gator/nph-query?catalog=allwise_p3as_psd&spatial=Cone'
       '&objstr=32.30011%20%2B0.78862&radius=615&radunits=arcsec&outfmt=1'
       '&selcols=designation,ra,dec,w1mpro,w2mpro,w1sigmpro,w2sigmpro,cc_flags,ext_flg,var_flg,ph_qual,nb,na,w1rchi2,w2rchi2')
REF_KEYS = 'designation ra dec w1mpro w2mpro cc_flags ext_flg ph_qual nb na w1rchi2 w2rchi2 dist'.split()
MATCH_KEYS = 'source_id mjd w1mpro w2mpro ph_qual cc_flags nb na dist'.split()
CASES = ('base','broad','q10','colour')
BANDS = ('W1','W2')


def save(suffix,rows):
    with (DATA/('j0209-control'+suffix+'.csv')).open('w',newline='') as f:
        out=DictWriter(f,list(rows[0]),lineterminator='\n')
        out.writeheader()
        for r in rows:
            out.writerow({k:format(v,'.13g') if isinstance(v,float) else v for k,v in r.items()})


def retrieve(folder,name,url):
    if folder=='--fetch':
        with urlopen(url,timeout=150) as f:
            return f.read().decode('ascii')
    return Path(folder,'j0209-'+name+'.tbl').read_text()


def field_data(folder):
    if not folder:
        return read('j0209-control-field')
    src=retrieve(folder,'field',FIELD).splitlines()
    i=next(i for i,l in enumerate(src) if l.startswith('|'))
    h=src[i]
    edges=[i for i,c in enumerate(h) if c=='|']
    field=[]
    for line in src[i+4:]:
        if not line.strip():
            continue
        row={h[a+1:b].strip():line[a:b].strip() for a,b in zip(edges,edges[1:])}
        field.append({k:row[k] for k in REF_KEYS})
    return sorted(field,key=lambda d:float(d['dist']))


def sep(a,b):
    ra,da,rb,db=[radians(float(q[k])) for q in (a,b) for k in ('ra','dec')]
    return 7200*degrees(asin(sqrt(sin((da-db)/2)**2+cos(da)*cos(db)*sin((ra-rb)/2)**2)))


def choose(field):
    out=[]
    for s in field:
        if s['ph_qual'][:2]!='AA' or s['ext_flg']!='0' or s['cc_flags']!='0000':
            continue
        if s['nb']!='1' or s['na']!='0' or not 30<=float(s['dist'])<=600:
            continue
        m1,m2=map(float,(s['w1mpro'],s['w2mpro']))
        if max(abs(m1-14.436),abs(m2-13.115))>1:
            continue
        if max(float(s['w1rchi2']),float(s['w2rchi2']))>2:
            continue
        near=min(sep(r,s) for r in field if r is not s)
        if near>=12:
            out.append(dict(id=len(out)+1,designation=s['designation'],ra=s['ra'],dec=s['dec'],
                            dist=s['dist'],nearest=near,w1mpro=m1,w2mpro=m2))
    assert len(out)==11
    return out[:10]


def on_frame(r):
    return (r['scan_id'],r['frame_num'])


def matches(folder,sources,targets):
    if not folder:
        return read('j0209-control-frames')
    out=[]
    for s in sources:
        url=URL.replace('32.30011%20%2B0.78862',s['ra']+'%20%2B'+s['dec'])
        rows=parse(retrieve(folder,'star-'+str(s['id']),url))
        seen=set()
        for r in sorted(rows,key=lambda row:float(row['mjd'])):
            frame=on_frame(r)
            if frame not in targets:
                continue
            q=targets[frame]
            assert q['mjd']==r['mjd'] and frame not in seen
            seen.add(frame)
            for k in ('qual_frame','qi_fact','saa_sep','moon_masked'):
                assert q[k]==r[k]
            out.append(dict(id=str(s['id']),target=q['source_id'],**{k:r[k] for k in MATCH_KEYS}))
    return out


def compute(case,sources,frames,targets,epochs):
    ids=[s['id'] for s in sources if case!='colour' or s['w1mpro']-s['w2mpro']>=.25]
    grouped=defaultdict(list)
    for r in frames:
        i=int(r['id'])
        if i not in ids or r['cc_flags']!='0000' or r['nb']!='1' or r['na']!='0':
            continue
        if any(c not in ('ABC' if case=='broad' else 'AB') for c in r['ph_qual']):
            continue
        q=targets[r['target']]
        if case=='q10' and q['qual_frame']!='10':
            continue
        grouped[i,int(q['epoch'])].append((r,q))
    series=[]
    results=[]
    for band in BANDS:
        key=band.lower()+'mpro'
        normalized=defaultdict(list)
        for i in ids:
            pairs=[]
            for j in range(1,23):
                rows=grouped[i,j]
                if len(rows)<3:
                    continue
                dm=median(float(r[key])-float(q[key]) for r,q in rows)
                mag=median(float(r[key]) for r,q in rows)
                pairs.append((j,dm,mag,len(rows)))
            assert sum(j<=13 for j,*_ in pairs)>=10
            base=median(dm for j,dm,_,_ in pairs if j<=13)
            control=median(mag for j,_,mag,_ in pairs if j<=13)
            for j,dm,mag,n in pairs:
                normalized[j].append((dm-base,control-mag))
                series.append(dict(case=case,band=band,id=i,epoch=j,n=n,dm=dm,mag=mag,
                                   ratio=10**(.4*(dm-base)),ctrl=10**(.4*(control-mag))))
        for j in range(1,23):
            dm,ref=zip(*normalized[j])
            v=median(dm)
            results.append(dict(case=case,band=band,epoch=j,mjd=epochs[j],late=int(j>13),
                                nstar=len(dm),dm=v,ratio=10**(.4*v),lo=10**(.4*min(dm)),
                                hi=10**(.4*max(dm)),ctrl=10**(.4*median(ref))))
        late=[r for r in results if r['band']==band and r['late']]
        print(case,band,'controls',len(ids),'late ratio median',round(median(r['ratio'] for r in late),4),
              'min',round(min(r['ratio'] for r in late),4),'reference median',
              round(median(r['ctrl'] for r in late),4))
    return series,results


def main(folder):
    field=field_data(folder)
    assert len(field)==1307
    sources=choose(field)
    targets={on_frame(r):r for r in read('j0209-late-frames') if r['keep']=='1'}
    frames=matches(folder,sources,targets)
    digest=sha256(''.join(','.join(r.values())+'\n' for r in field+frames).encode()).hexdigest()
    if digest!='9bb79827d42eb9327ba0ab8c1f129c878090e4156f38317d96f06c00ea2eda7f':
        raise ValueError('Catalog checksums changed. Verify the field and matches. '+digest)
    print('Field + control SHA-256',digest)
    qmap={q['source_id']:q for q in targets.values()}
    epochs={int(r['epoch']):r['mjd'] for r in read('j0209-late')}
    series,results=[],[]
    for case in CASES:
        a,b=compute(case,sources,frames,qmap,epochs)
        series.extend(a)
        results.extend(b)
    if folder:
        save('-field',field)
        save('-frames',frames)
    save('-stars',sources)
    save('-series',series)
    save('',results)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--fetch',action='store_true')
    parser.add_argument('--cache',type=Path)
    args=parser.parse_args()
    main('--fetch' if args.fetch else args.cache)
