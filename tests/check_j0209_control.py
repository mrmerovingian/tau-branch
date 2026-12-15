"""Independent selection and same-frame photometric ratios, all visits and controls."""
from collections import defaultdict
import csv
from math import cos,dist,isclose,radians,sin,asin,degrees
from pathlib import Path
from statistics import median

DATA=Path(__file__).resolve().parents[1]/'data'


def read(stem):
    with (DATA/('j0209-'+stem+'.csv')).open() as f:
        return list(csv.DictReader(f))


def point(r):
    a,b=radians(float(r['ra'])),radians(float(r['dec']))
    return cos(a)*cos(b),sin(a)*cos(b),sin(b)


def check(x,y):
    assert isclose(float(x),float(y),rel_tol=1e-10,abs_tol=1e-11),(x,y)


def main():
    field=read('control-field')
    xyz=[point(s) for s in field]
    selected=[]
    for i,r in enumerate(field):
        if r['ph_qual'][:2]!='AA' or (r['cc_flags'],r['ext_flg'],r['nb'],r['na'])!=('0000','0','1','0'):
            continue
        if not (30<=float(r['dist'])<=600 and 13.436<=float(r['w1mpro'])<=15.436
                and 12.115<=float(r['w2mpro'])<=14.115):
            continue
        if float(r['w1rchi2'])>2 or float(r['w2rchi2'])>2:
            continue
        nearest=7200*degrees(asin(min(dist(xyz[i],q) for j,q in enumerate(xyz) if j!=i)/2))
        if nearest>=12:
            selected.append((float(r['dist']),r['designation'],nearest))
    assert len(field)==1307 and len(selected)==11
    stars=read('control-stars')
    assert len(stars)==10
    for r,(offset,name,near) in zip(stars,sorted(selected)):
        assert r['designation']==name
        check(r['nearest'],near)
        check(r['dist'],offset)
    t={r['source_id']:r for r in read('late-frames') if r['keep']=='1'}
    matched=read('control-frames')
    assert len(matched)==len({(s['id'],s['target']) for s in matched})==2085
    assert all(s['mjd']==t[s['target']]['mjd'] and
               s['source_id'].split('-')[0]==s['target'].split('-')[0] for s in matched)
    series=read('control-series')
    results=read('control')
    assert len(series)==1446 and len(results)==176
    for case in ('base','q10','broad','colour'):
        pairs=defaultdict(list)
        for r in matched:
            j=r['id']
            q=t[r['target']]
            if r['nb']!='1' or r['na']!='0' or int(r['cc_flags']):
                continue
            if case=='colour' and j not in ('1','2','6'):
                continue
            if case=='q10' and q['qual_frame']!='10':
                continue
            if not set(r['ph_qual'])<=set('ABC' if case=='broad' else 'AB'):
                continue
            pairs[j,q['epoch']].append((r,q))
        if case=='base':
            assert sum(map(len,pairs.values()))==2019 and len(pairs)==220
        for band in ('W1','W2'):
            key=band.lower()+'mpro'
            # Work directly in thousandths of a magnitude.
            group=defaultdict(dict)
            for (j,epoch),items in pairs.items():
                if len(items)<3:
                    continue
                x=[(round(1000*float(r[key])),round(1000*float(q[key]))) for r,q in items]
                group[j][epoch]=(median(m-u for m,u in x),median(m for m,u in x),len(x))
            aggregate=defaultdict(list)
            subset=[r for r in series if r['case']==case and r['band']==band]
            assert len(subset)==sum(map(len,group.values()))
            for r in subset:
                p=group[r['id']]
                a,b,n=p[r['epoch']]
                assert n==int(r['n'])
                check(a,float(r['dm'])*1000)
                check(b,float(r['mag'])*1000)
                signal=a-median(u for k,(u,_,_) in p.items() if int(k)<=13)
                background=median(v for k,(_,v,_) in p.items() if int(k)<=13)-b
                check(10**(signal/2500),r['ratio'])
                check(10**(background/2500),r['ctrl'])
                aggregate[r['epoch']].append((signal,background))
            for row in results:
                if (row['case'],row['band'])!=(case,band):
                    continue
                differences,controls=zip(*aggregate[row['epoch']])
                check(row['dm'],median(differences)/1000)
                assert int(row['nstar'])==len(differences)
                for col,stat in [('lo',min),('hi',max),('ratio',median)]:
                    check(row[col],10**(stat(differences)/2500))
                check(row['ctrl'],10**(median(controls)/2500))
                if int(row['epoch'])>13:
                    assert median(differences)>0
                    if case=='base':
                        assert min(differences)>0 and len(differences)==10
    print('AllWISE: 10 of 11 matches selected. NEOWISE: 2019 pairs, both bands, four cuts checked.')


if __name__=='__main__':
    main()
