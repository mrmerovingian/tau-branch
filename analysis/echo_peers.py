"""Matched sample of 40 Stripe 82 control quasars plus the six earlier targets."""
from argparse import ArgumentParser
from collections import Counter,defaultdict
from concurrent.futures import ThreadPoolExecutor
from csv import DictReader,DictWriter
from hashlib import sha256
from math import isclose,isfinite,log10
from pathlib import Path
from statistics import median
import subprocess
from time import sleep

if __package__:
    from .j0209_late import URL, CUT, parse, select, summary
else:
    from j0209_late import URL, CUT, parse, select, summary

DATA=Path(__file__).resolve().parents[1]/'data'
TARGET='1716222'
FIVE=('2578827','1561676','36047','1413956','1666630')


def read(name):
    with (DATA/(name+'.csv')).open() as f:
        return list(DictReader(f))


def output(suffix,records):
    path=DATA/('echo-peers'+suffix+'.csv')
    with path.open('w',newline='') as f:
        w=DictWriter(f,list(records[0]),lineterminator='\n')
        w.writeheader()
        w.writerows(records)


def distance(q):
    return (((float(q['z'])-.786)/.25)**2+((float(q['logL'])-45.13)/.5)**2+
            (log10(float(q['opt'])/.0143)/.5)**2)


def sample():
    eligible={q['id']:q for q in read('echo-sample') if q['sample']=='2'
              and min(int(q['n1']),int(q['n2']))>=10 and float(q['opt'])>0 and int(q['nopt'])>0}
    order=sorted(set(eligible)-set(FIVE)-{TARGET},key=lambda i:(distance(eligible[i]),i))
    items=[(TARGET,'target',0)]+[(i,'peer',j) for j,i in enumerate(order[:40],1)]
    items.extend((i,'six','') for i in FIVE)
    results=[]
    for i,group,rank in items:
        q=eligible[i]
        results.append(dict(id=i,sdss=q['sdss'],group=group,rank=rank,distance=distance(q),
                            z=q['z'],logL=q['logL'],opt=q['opt'],nopt=q['nopt'],n1=q['n1'],n2=q['n2']))
    return results


YANG='https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=J/ApJ/900/58/table4&-out.all&-out.max=1000'
SEAL='a9662c601f169ddd1eecb5e949115d285bca33b79673d70a01296eefa68d8984'


def fixed():
    file=DATA/'echo-peers.csv'
    assert sha256(file.read_bytes()).hexdigest()==SEAL
    rows=read('echo-peers')
    rebuilt=sample()
    assert len(rows)==len(rebuilt)==46
    for row, expected in zip(rows,rebuilt):
        assert all(row[k]==str(v) for k,v in expected.items() if k!='distance')
        assert isclose(float(row['distance']),expected['distance'],rel_tol=1.e-14)
    return rows


def quasar_positions(cache,group):
    lines=[l.rstrip('\n').split('\t') for l in (cache/'yang.tsv').read_text().splitlines() if l.strip() and l[0]!='#']
    byid={r[1].strip():r for r in lines[3:]}
    assert len(byid)==587 and lines[0][1:6]==['DBID','RAJ2000','DEJ2000','z','logLbol']
    pos={}
    for q in group:
        row=byid[q['id']]
        assert abs(float(row[4])-float(q['z']))<.0011 and abs(float(row[5])-float(q['logL']))<.006
        pos[q['id']]=(f'{float(row[2]):.6f}',f'{float(row[3]):+.6f}')
    return pos


def request(url):
    return subprocess.check_output(['curl','-fsSL','--max-time','110','--retry','1',url])


def fetch(cache):
    group=fixed()
    cache.mkdir(parents=True,exist_ok=True)
    if not (cache/'yang.tsv').exists():
        (cache/'yang.tsv').write_bytes(request(YANG))
    pos=quasar_positions(cache,group)
    def get(i):
        path=cache/(i+'.tbl')
        if path.exists():
            return
        ra,dec=pos[i]
        try:
            url=URL.replace('32.30011%20%2B0.78862',ra+'%20'+dec.replace('+','%2B'))
            raw=request(url)
            items=parse(raw.decode('ascii'))
            assert b'RowsRetrieved' in raw
            path.write_bytes(raw)
            print(i,len(items),'exposures retrieved',flush=True)
        except (ValueError,subprocess.CalledProcessError,StopIteration,AssertionError) as exc:
            print('Failed',i,str(exc)[:100],flush=True)
        sleep(3)
    # One serial stream per worker. No more than two simultaneous searches.
    ids=[q['id'] for q in group if q['id']!=TARGET]
    with ThreadPoolExecutor(max_workers=2) as pool:
        first=pool.submit(get,ids[0])
        sleep(2)
        list(pool.map(get,ids[1:]))
        first.result()
    missing=[i for i in ids if not (cache/(i+'.tbl')).exists()]
    if missing:
        raise RuntimeError('Queries missing. Retry without changing the fixed cohort: '+str(missing))


# A/B and A/B/C checks use identical positions, visits and ancillary quality cuts.
KEEP=('id source_id scan_id frame_num mjd ra dec dist w1mpro w1sigmpro w2mpro w2sigmpro '
      'ph_qual cc_flags qual_frame qi_fact saa_sep moon_masked nb na').split()
MIN_FRAMES=5
STAMP='0425b28ea2979b54f51952b4e1e6a87fadc169ef1bf3f1973339c029c8d05b22'


def archive(cache):
    records=[]
    for u in fixed():
        i=u['id']
        if i==TARGET:
            rows=read('j0209-late-frames')
        else:
            rows=parse((cache/(i+'.tbl')).read_text())
        for r in sorted(rows,key=lambda q:(float(q['mjd']),q['source_id'])):
            records.append({k:i if k=='id' else r[k] for k in KEEP})
    return records


def group_times(rows):
    visits=[]
    for r in rows:
        if not visits or float(r['mjd'])-float(visits[-1][-1]['mjd'])>30:
            visits.append([])
        visits[-1].append(r)
    return visits


def good(r,letters):
    # CUT is enforced on visits, not individual exposures. Setting late=1 here
    # bypasses the old within-visit date cut without changing quality criteria.
    if not select(dict(r,late=1),'broad') or len(r['ph_qual'])!=2:
        return False
    if any(c not in letters for c in r['ph_qual']):
        return False
    for b in ('w1','w2'):
        if any(r[b+k] in ('null','') for k in ('mpro','sigmpro')):
            return False
        if not isfinite(float(r[b+'mpro'])) or not 0<float(r[b+'sigmpro'])<float('inf'):
            return False
    return True


def reduce_visits(rows):
    visits=[]
    epochs=[]
    byid=defaultdict(list)
    for r in rows:
        byid[r['id']].append(r)
    for i,points in byid.items():
        assert len(points)==len(set(r['source_id'] for r in points))
        duplicates=Counter((r['scan_id'],r['frame_num']) for r in points)
        for e,part in enumerate(group_times(points),1):
            begin,end=part[0]['mjd'],part[-1]['mjd']
            late=int(float(begin)>CUT)
            cross=int(float(begin)<=CUT<float(end))
            for r in part:
                # Reject ambiguous identifications without searching for a brighter match.
                unique=duplicates[r['scan_id'],r['frame_num']]==1
                r.update(epoch=e,late=late,cross=cross,good=int(unique and good(r,'AB')),
                         abc=int(unique and good(r,'ABC')))
            main=[r for r in part if r['good']]
            partial=[r for r in main if float(r['mjd'])<=CUT]
            broad=[r for r in part if r['abc']]
            valid=len(main)>=MIN_FRAMES and not cross
            visit=dict(id=i,epoch=e,late=late,n_total=len(part),n_good=len(main),valid=int(valid),
                       cross=cross,start=begin,end=end)
            for alternative,support,include in [('early',partial,cross),('abc',broad,not cross)]:
                alt=dict(n=len(support),mjd='',w1='',e1='',w2='',e2='')
                if len(support)>=MIN_FRAMES and include:
                    for b in (1,2):
                        row=summary(support,e,'W'+str(b),'base')
                        alt.update(mjd=row['mjd'])
                        alt['w'+str(b)],alt['e'+str(b)]=row['flux'],row['err']
                visit.update({k+'_'+alternative:x for k,x in alt.items()})
            visits.append(visit)
            if valid:
                for b in ('W1','W2'):
                    row=summary(main,e,b,'base')
                    epochs.append(dict(id=i,**row))
    return visits,epochs


def compare(visits,epochs,case):
    pairs=defaultdict(lambda:[[],[]])
    if case!='abc':
        for r in epochs:
            if r['band']=='W1':
                pairs[r['id']][r['late']].append([r['flux']])
            else:
                pairs[r['id']][r['late']][-1].append(r['flux'])
    if case in ('partial','abc'):
        ext='early' if case=='partial' else 'abc'
        for v in visits:
            if v['mjd_'+ext]!='':
                pairs[v['id']][v['late']].append([v['w1_'+ext],v['w2_'+ext]])
    early,late=(12,8) if case=='strict' else (8,5)
    estimates={}
    for i,(a,b) in pairs.items():
        if len(a)>=early and len(b)>=late:
            ref=list(map(median,zip(*a)))
            ratios=[median(y)/x-1 for x,y in zip(ref,zip(*b))]
            estimates[i]=(min(ratios),all(x>base for pair in b for x,base in zip(pair,ref)))
    threshold=estimates[TARGET][0]
    peers=[z for i,z in estimates.items() if i not in FIVE and i!=TARGET]
    print(case,'J0209',round(threshold,6),'peer n',len(peers),'at least as large',
          sum(s>=threshold for s,_ in peers),'strictly larger',sum(s>threshold for s,_ in peers),
          'all late above',sum(j for _,j in peers),'other six',len(estimates)-1-len(peers))


def process(cache=None):
    cohort=fixed()
    if cache:
        rows=archive(cache)
    else:
        rows=[{k:r[k] for k in KEEP} for r in read('echo-peers-frames')]
    digest=sha256(''.join(','.join(r.values())+'\n' for r in rows).encode('ascii')).hexdigest()
    if digest!=STAMP:
        raise ValueError('Unexpected NEOWISE records. Check source data before updating.')
    assert {r['id'] for r in rows}=={q['id'] for q in cohort}
    print('Source SHA-256',digest)
    visits,epochs=reduce_visits(rows)
    print('Exposure count',len(rows),'visits',len(visits),'valid',len(epochs)//2,
          'cross',sum(r['cross'] for r in visits),'valid partial',sum(bool(r['mjd_early']) for r in visits))
    for case in ('primary','strict','abc','partial'):
        compare(visits,epochs,case)
    if cache:
        output('-frames',rows)
    output('-visits',visits)
    output('-epochs',epochs)


def main():
    p=ArgumentParser(description=__doc__)
    modes=p.add_mutually_exclusive_group()
    modes.add_argument('--cache',type=Path,help='Read the cached IRSA tables')
    modes.add_argument('--fetch',type=Path,help='Retrieve missing IRSA tables in this cache')
    modes.add_argument('--sample',action='store_true',help='Reproduce the target list from Mandal table 4')
    args=p.parse_args()
    if args.sample:
        if not (DATA/'echo-peers.csv').exists():
            output('',sample())
        print('Matched cohort:',len(fixed()),'objects.',SEAL)
        return
    if args.fetch:
        fetch(args.fetch)
    process(args.cache or args.fetch)


if __name__=='__main__':
    main()
