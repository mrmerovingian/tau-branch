"""Offline checks of preselection, matched NEOWISE visits, and sensitivity masks."""
from collections import Counter,defaultdict
import csv
from decimal import Decimal as D, getcontext
from hashlib import sha256
from math import isclose
from pathlib import Path
from statistics import median

DATA=Path(__file__).resolve().parents[1]/'data'
T='1716222'
CUT=D(58847)
getcontext().prec=34
ALPHA=D(10).ln()/D('2.5')
ZERO={b:D(3631000)*(-ALPHA*D(d)).exp() for b,d in ((1,'2.699'),(2,'3.339'))}


def read(name):
    with (DATA/(name+'.csv')).open() as f:
        return list(csv.DictReader(f))


def close(x,y):
    assert isclose(float(x),float(y),rel_tol=1e-12,abs_tol=1e-12),(x,y)


def cohort():
    path=DATA/'echo-peers.csv'
    assert sha256(path.read_bytes()).hexdigest()=='a9662c601f169ddd1eecb5e949115d285bca33b79673d70a01296eefa68d8984'
    six={r['id'] for r in read('echo-six-flux')}
    candidates=[r for r in read('echo-sample') if r['sample']=='2' and min(int(r['n1']),int(r['n2']))>=10
                and D(r['opt'])>0 and int(r['nopt'])>=1]
    def d(r):
        a=(D(r['z'])-D('.786'))*4
        b=(D(r['logL'])-D('45.13'))*2
        c=2*(D(r['opt'])/D('.0143')).log10()
        return a*a+b*b+c*c
    ranked=sorted((d(r),r['id']) for r in candidates if r['id'] not in six)
    rows=read('echo-peers')
    assert len(six)==6 and T in six and len(ranked)==389 and len(rows)==46
    assert [r['id'] for r in rows if r['group']=='peer']==[i for _,i in ranked[:40]]
    assert [int(r['rank']) for r in rows if r['group']=='peer']==list(range(1,41))
    assert {r['id'] for r in rows if r['group']=='six'}==six-{T}
    assert [r['id'] for r in rows if r['group']=='target']==[T]
    for r in rows:
        x,=[u for u in candidates if u['id']==r['id']]
        for k in 'sdss z logL opt nopt n1 n2'.split():
            assert r[k]==x[k]
        close(r['distance'],d(x))
    return rows


def band_data(rows,b):
    m='w'+str(b)
    signal=[ZERO[b]*(-ALPHA*D(r[m+'mpro'])).exp() for r in rows]
    n=len(rows)
    error2=sum((ALPHA*f*D(r[m+'sigmpro']))**2 for f,r in zip(signal,rows))
    avg=sum(signal)/n
    stat=error2.sqrt()/n
    var=sum((f-avg)**2 for f in signal)/(n*(n-1))
    return avg,max(stat,var.sqrt()),stat,var.sqrt()


def check():
    source=cohort()
    frames=read('echo-peers-frames')
    visits=read('echo-peers-visits')
    out=read('echo-peers-epochs')
    assert (len(frames),len(visits),len(out))==(12255,994,1560)
    checksum=sha256(''.join(','.join(list(r.values())[:-5])+'\n' for r in frames).encode('ascii'))
    assert checksum.hexdigest()=='0425b28ea2979b54f51952b4e1e6a87fadc169ef1bf3f1973339c029c8d05b22'
    epochs={(r['id'],int(r['epoch']),int(r['band'][1])):r for r in out}
    assert len(epochs)==len(out)
    log={(r['id'],int(r['epoch'])):r for r in visits}
    data=defaultdict(list)
    grouped=defaultdict(list)
    for r in frames:
        data[r['id']].append(r)
        assert 0<=float(r['dist'])<=3 and r['source_id'].startswith(r['scan_id']+r['frame_num'].zfill(3)+'-')
    assert set(data)=={s['id'] for s in source}
    for i,rows in data.items():
        t=sorted(D(r['mjd']) for r in rows)
        assert t==[D(r['mjd']) for r in rows]
        counts=Counter(r['source_id'].split('-')[0] for r in rows)
        epoch=0
        for index,r in enumerate(rows):
            if index==0 or t[index]-t[index-1]>30:
                epoch+=1
            assert epoch==int(r['epoch'])
            grouped[i,epoch].append(r)
            valid=(r['cc_flags']=='0000' and r['moon_masked']=='00' and r['nb']=='1' and r['na']=='0'
                   and int(r['qual_frame'])*D(r['qi_fact'])>0 and D(r['saa_sep'])>5
                   and counts[r['source_id'].split('-')[0]]==1)
            for flag,codes in [('good',{'AA','AB','BA','BB'}),('abc',{a+b for a in 'ABC' for b in 'ABC'})]:
                assert int(r[flag])==(valid and r['ph_qual'] in codes)
    assert len(grouped)==len(visits)==len(log)
    assert len(epochs)==2*sum(int(r['valid']) for r in visits)
    original={(int(r['epoch']),r['band']):r for r in read('j0209-late')}
    pairs={key:defaultdict(lambda:[[],[]]) for key in ['primary','strict','abc','partial']}
    for (i,e),all_rows in grouped.items():
        v=log[i,e]
        end=D(all_rows[-1]['mjd'])
        start=D(all_rows[0]['mjd'])
        late=int(start>CUT)
        cross=int(start<=CUT<end)
        assert int(v['late'])==late and int(v['cross'])==cross and D(v['start'])==start and D(v['end'])==end
        assert int(v['n_total'])==len(all_rows)
        assert all(int(r['late'])==late and int(r['cross'])==cross for r in all_rows)
        a=[r for r in all_rows if r['good']=='1']
        subsets=[('good',a,not cross),('abc',[r for r in all_rows if r['abc']=='1'],not cross),
                 ('early',[r for r in a if D(r['mjd'])<=CUT],cross)]
        for attr,group,eligible in subsets:
            assert len(group)==int(v['n_'+attr])
            use=bool(eligible and len(group)>=5)
            if attr=='good':
                assert use==int(v['valid']) and use==((i,e,1) in epochs)==((i,e,2) in epochs)
            else:
                assert use==bool(v['mjd_'+attr])
            if not use:
                continue
            mjd=sum(D(r['mjd']) for r in group)/len(group)
            values=[]
            for b in (1,2):
                f,s,se,sd=band_data(group,b)
                values.append(f)
                if attr=='good':
                    r=epochs[i,e,b]
                    assert int(r['late'])==late and int(r['n'])==len(group)
                    for k,value in zip(('mjd','flux','err','stat','scatter'),(mjd,f,s,se,sd)):
                        close(r[k],value)
                else:
                    close(v[f'w{b}_'+attr],f)
                    close(v[f'e{b}_'+attr],s)
                    close(v['mjd_'+attr],mjd)
                if i==T and attr!='abc':
                    r=original[e,'W'+str(b)]
                    close(r['flux'],f)
                    close(r['err'],s)
                    close(r['mjd'],mjd)
            for key in {'good':['primary','strict','partial'],'abc':['abc'],'early':['partial']}[attr]:
                pairs[key][i][late].append(values)
    assert (T,13,1) not in epochs and log[T,13]['cross']=='1' and log[T,13]['n_early']=='9'
    assert sum(int(v['cross']) for v in visits)==1
    assert sum(k[0]==T for k in epochs)==42
    control={u['id'] for u in source if u['group']=='peer'}
    results={}
    for key,scores in pairs.items():
        pre,post=(12,8) if key=='strict' else (8,5)
        compare={}
        for i,(a,b) in scores.items():
            if i!=T and i not in control or len(a)<pre or len(b)<post:
                continue
            gains=[[point[j]/median(row[j] for row in a)-1 for point in b] for j in (0,1)]
            compare[i]=(min(map(median,gains)),min(map(min,gains))>0)
        score=compare.pop(T)[0]
        if key!='partial':
            close(score,'0.19373233083388053')
        leaders={i for i,(s,flag) in compare.items() if s>score}
        assert leaders==({'3944719','3965959','25819','4065339'} if key=='abc' else set())
        results[key]=(len(compare),sum(x>=score for x,_ in compare.values()),sum(flag for _,flag in compare.values()))
    assert results=={'primary':(28,0,3),'strict':(13,0,2),'abc':(37,4,3),'partial':(28,0,3)}
    print('Matched NEOWISE cohort: counts, >= J0209, all late brighter',results)


if __name__=='__main__':
    check()
