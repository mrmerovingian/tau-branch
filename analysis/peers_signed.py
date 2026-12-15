"""NEOWISE-R signed photometry, exposure footprints and visit selection."""
from collections import Counter,defaultdict
from concurrent.futures import ThreadPoolExecutor
from csv import DictWriter
from math import log10,sqrt,isfinite
from pathlib import Path
from statistics import median,mean,stdev
import subprocess
import sys
from time import sleep
from echo_peers import DATA,quasar_positions,YANG,URL,fixed,read,TARGET
from j0209_late import OFFSETS,select,CUT

SOURCE='source_id,scan_id,frame_num,mjd,w1flux,w1sigflux,w2flux,w2sigflux'
META='https://irsa.ipac.caltech.edu/ibe/search/wise/neowiser/p1bm_frm?POS={ra},{dec}&columns=scan_id,frame_num,band,magzp,mjd_obs'


def urls(i,positions):
    ra,dec=positions[i]
    if i==TARGET:
        ra,dec='32.30011','+0.78862'
    source=URL.split('&selcols=')[0].replace('32.30011%20%2B0.78862',ra+'%20'+dec.replace('+','%2B'))
    return {'flux':source+'&selcols='+SOURCE,'meta':META.format(ra=ra,dec=dec.lstrip('+'))}


def records(text):
    lines=text.splitlines()
    h=next(i for i,s in enumerate(lines) if s.startswith('|'))
    fields=[s.strip() for s in lines[h].split('|')[1:-1]]
    data=[dict(zip(fields,s.split(),strict=True)) for s in lines[h+4:] if s.strip()]
    assert len(data)==int(next(l for l in lines if 'RowsRetrieved' in l).split('=')[-1].strip())
    return data


def fetch(folder):
    folder.mkdir(parents=True,exist_ok=True)
    def request(url):
        return subprocess.check_output(['curl','-fsSL','--max-time','75','--retry','1',url])
    if not (folder/'yang.tsv').exists():
        (folder/'yang.tsv').write_bytes(request(YANG))
    objects=fixed()
    pos=quasar_positions(folder,objects)
    jobs=[(o['id'],name,url) for o in objects for name,url in urls(o['id'],pos).items()]
    def run(job):
        i,name,url=job
        file=folder/(i+'-'+name+'.tbl')
        if file.exists():
            return True
        try:
            raw=request(url)
            result=records(raw.decode('ascii'))
            assert len(result)>20
            file.write_bytes(raw)
            print(i,name,len(result),flush=True)
            sleep(2)
            return True
        except (subprocess.CalledProcessError,ValueError,AssertionError,StopIteration) as exc:
            print('missing',i,name,str(exc)[:80],flush=True)
            return False
    with ThreadPoolExecutor(max_workers=2) as pool:
        checked=list(pool.map(run,jobs))
        if not all(checked):
            raise RuntimeError('Incomplete download. Rerun --fetch for pending requests.')


if __name__=='__main__' and sys.argv[1:2]==['--fetch']:
    fetch(Path(sys.argv[2]))


def save(key,rows):
    with (DATA/('peers-signed-'+key+'.csv')).open('w',newline='') as f:
        w=DictWriter(f,list(rows[0]),lineterminator='\n')
        w.writeheader()
        w.writerows(rows)
    print(key,len(rows))


def archive(folder):
    additional=[]
    image=[]
    old=defaultdict(dict)
    for r in read('echo-peers-frames'):
        old[r['id']][r['source_id']]=r
    for obj in fixed():
        i=obj['id']
        def table(name):
            return records((folder/(i+'-'+name+'.tbl')).read_text())
        src=table('flux')
        frames=table('meta')
        assert len(old[i])==len(src) and {v['source_id'] for v in src}==set(old[i])
        for p in src:
            z=old[i][p['source_id']]
            assert all(z[k]==p[k] for k in ('scan_id','frame_num','mjd'))
            additional.append(dict(id=i,source_id=p['source_id'],
                            **{k:p[k] for k in SOURCE.split(',')[4:]}))
        seen=set()
        for q in frames:
            k=(q['scan_id'],q['frame_num'],q['band'])
            assert k not in seen and k[-1] in ('1','2')
            seen.add(k)
            image.append(dict(id=i,**{k:q[k] for k in ('scan_id','frame_num','band','magzp','mjd_obs')}))
    save('dn',sorted(additional,key=lambda r:(r['id'],r['source_id'])))
    save('meta',sorted(image,key=lambda r:(r['id'],r['mjd_obs'],r['band'],r['scan_id'])))


def fluxes():
    meta={(m['id'],m['scan_id'],m['frame_num'],m['band']):m for m in read('peers-signed-meta')}
    raw={(s['id'],s['source_id']):s for s in read('peers-signed-dn')}
    for r in read('echo-peers-frames'):
        x=raw[r['id'],r['source_id']]
        pair=dict(id=r['id'],epoch=r['epoch'],late=int(r['late']),mjd=float(r['mjd']),
                  ab=int(r['good']),abc=int(r['abc']),cross=int(r['cross']))
        valid=select(dict(r,late=1),'broad')
        for b in '12':
            m=meta.get((r['id'],r['scan_id'],r['frame_num'],b))
            if m is None or m['magzp']=='null':
                valid=False
                continue
            assert abs(float(m['mjd_obs'])-float(r['mjd']))<.0001
            if any(x['w'+b+k]=='null' for k in ('flux','sigflux')):
                valid=False
                continue
            zp=float(m['magzp'])
            dn,dv=(float(x['w'+b+k]) for k in ('flux','sigflux'))
            if not (dv>0 and all(map(isfinite,[dn,dv,zp]))):
                valid=False
                continue
            if r['ph_qual'][int(b)-1] in 'ABC':
                assert abs(zp-2.5*log10(dn)-float(r['w'+b+'mpro']))<.0007
            factor=3631000*10**(-.4*(zp+OFFSETS['W'+b]))
            pair['w'+b]=factor*dn
            pair['e'+b]=factor*dv
        if valid:
            yield pair


def summarise():
    groups=defaultdict(list)
    frames=list(fluxes())
    print('valid',len(frames),'negative',sum(r['w1']<0 or r['w2']<0 for r in frames))
    for v in frames:
        if not v['cross']:
            groups[v['id'],v['epoch']].append(v)
    visits=[]
    for old in read('echo-peers-visits'):
        i,j=old['id'],old['epoch']
        rr=groups[i,j]
        if len(rr)<5:
            continue
        item=dict(id=i,epoch=int(j),late=int(old['late']),ab=int(old['valid']),
                  mjd=mean(r['mjd'] for r in rr),n=len(rr),n_ab=sum(u['ab'] for u in rr),
                  n_abc=sum(u['abc'] for u in rr))
        for k in ('1','2'):
            y=[r['w'+k] for r in rr]
            item['w'+k]=mean(y)
            item['e'+k]=max(stdev(y)/sqrt(len(rr)),sqrt(sum(r['e'+k]**2 for r in rr))/len(rr))
        visits.append(item)
    save('visits',visits)
    changes=[]
    for o in fixed():
        v=[u for u in visits if u['id']==o['id']]
        for kind in ('all','same'):
            if kind=='same':
                v=[u for u in v if u['ab']]
            pre=[u for u in v if not u['late']]
            post=[u for u in v if u['late']]
            a=dict(id=o['id'],sample=o['group'],kind=kind,early=len(pre),late=len(post),
                   rise1='',rise2='',gain='',above='',floor='')
            if len(pre)>=8 and len(post)>=5:
                floors=[]
                for k in ('1','2'):
                    baseline=median(r['w'+k] for r in pre)
                    assert baseline>0
                    a['rise'+k]=median(r['w'+k] for r in post)/baseline-1
                    floors.append(min(r['w'+k] for r in post)/baseline-1)
                a.update(gain=min(a['rise1'],a['rise2']),above=int(min(floors)>0),floor=min(floors))
            changes.append(a)
    save('rise',changes)
    for mode in ('same','all'):
        t=next(r for r in changes if r['sample']=='target' and r['kind']==mode)
        p=[r for r in changes if r['sample']=='peer' and r['kind']==mode and r['gain']!='']
        print(mode,t,len(p),sum(r['gain']>=t['gain'] for r in p),sum(r['above'] for r in p))


if __name__=='__main__':
    if sys.argv[1:2]==['--archive']:
        archive(Path(sys.argv[2]))
    if sys.argv[1:2]!=['--fetch']:
        summarise()
