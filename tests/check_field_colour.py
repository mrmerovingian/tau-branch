"""Reconstruct per-day colours independently by deleting all visits on the target date."""
import csv
import math
from collections import defaultdict
from datetime import date,timedelta
from fractions import Fraction as F
from pathlib import Path
from statistics import median

DATA = Path(__file__).resolve().parents[1]/'data'


def read(name):
    with (DATA/(name+'.csv')).open() as f:
        return list(csv.DictReader(f))


def separation(a,b):
    x,y,u,v = map(math.radians,(*a,*b))
    z = math.sin((y-v)/2)**2+math.cos(y)*math.cos(v)*math.sin((x-u)/2)**2
    return 7200*math.degrees(math.asin(math.sqrt(z)))


def check():
    src,refs,extra = map(read,('dense-observed','rapid-controls','field-colour-extra'))
    assert (len(src),len(refs),len(extra))==(1190,8593,9719)
    target = {r['oid'] for r in src}
    meta = {r['expid']:r for r in src}
    times = {e:F(m['hjd']) for e,m in meta.items()}
    day = {e:F(m['mjd'])//1 for e,m in meta.items()}
    annual = {d:(date(1858,11,17)+timedelta(days=d)).year for d in set(day.values())}
    test = {r['expid'] for r in refs}
    assert len(test)==696
    needed = {(day[r['expid']],r['band'],r['oid']) for r in refs+src if r['expid'] in test}
    assert len(needed)==3743
    obs = defaultdict(lambda:defaultdict(dict))
    xy,bands = defaultdict(list),{}
    for v in src+refs+extra:
        o,e = v['oid'],v['expid']
        assert bands.setdefault(o,v['band'])==v['band']==meta[e]['band']
        assert e not in obs[o][day[e]] and F(v['magerr'])>0
        obs[o][day[e]][e] = F(v['mag'])
        xy[o].append((float(v['ra']),float(v['dec'])))
    centre = {o:tuple(map(median,zip(*positions))) for o,positions in xy.items()}
    assert len(centre)==37
    groups = {}
    for o,p in centre.items():
        near = [k for k,q in centre.items() if separation(p,q)<1]
        assert len(near)==len({bands[k] for k in near})
        groups[o] = tuple(next((k for k in near if bands[k]==b),'') for b in 'gr')
    candidates,accepted = defaultdict(list),{}
    for r in read('field-colour-ps1'):
        p = r['g_oid'],r['r_oid']
        dist = separation(centre[p[0] or p[1]],(float(r['ramean']),float(r['decmean'])))
        assert dist<1 and abs(dist-float(r['sep_arcsec']))<0.000002
        candidates[p].append(r)
    assert candidates.keys()==set(groups.values()) and len(candidates)==19
    for p,matches in candidates.items():
        for r in matches:
            assert len(matches)==int(r['matches'])
            # In these data the accepted objects all have the same high-quality flags.
            ok = len(matches)==1 and r['qualityflag']=='60' and all(
                int(r[b+'flags'])==0x1c138 and int(r[b+'meanpsfmagnpt'])>=3 and
                0<float(r[b+'meanpsfmagerr'])<=.02 and float(r[b+'qfperfect'])>=.95 for b in 'gr')
            assert ok==bool(int(r['accepted']))==bool(r['colour'])
            if ok:
                accepted[p] = F(r['gmeanpsfmag'])-F(r['rmeanpsfmag'])
                assert accepted[p]==F(r['colour'])
    assert len(accepted)==14 and not (set(accepted)&{groups[o] for o in target})
    full,repeat = {},{}
    for p in candidates:
        g,r = p
        full[p],repeat[p] = {},{}
        for d in set(obs[g])&set(obs[r]):
            options = [(abs(times[a]-times[b]),a,b) for a in obs[g][d] for b in obs[r][d]]
            _,a,b = min(options)
            # Solve the two calibration equations exactly for this date.
            c,diff = F(meta[a]['clrcoeff'])-F(meta[b]['clrcoeff']),obs[g][d][a]-obs[r][d][b]
            full[p][d] = diff/(1-c)
            if g in target or (a in test and b in test):
                repeat[p][d] = full[p][d]
    assert sum(map(len,full.values()))==3815
    assert {(r['g_oid'],r['r_oid'],int(r['mjd']),F(r['colour'])) for r in read('rapid-colour')}=={
        (*p,d,c) for p,cols in repeat.items() if any((58237,'g',p[0])==k for k in needed)
        for d,c in cols.items() if d!=58237}
    errors = [abs(median(v.values())-accepted[p]) for p,v in full.items() if v and p in accepted]
    assert len(errors)==13 and .00698096<float(median(errors))<.006981
    assert .03829276<float(max(errors))<.03829277
    missing = defaultdict(list)
    for v in read('field-colour'):
        t,o = int(v['mjd']),v['oid']
        needed.remove((t,v['band'],o))
        p = groups[o]
        assert (F(v['ps1']) if v['ps1'] else None)==accepted.get(p)
        assert v['global'] or v['ps1']
        for name,values in [('global',full),('annual',full),('repeat',repeat)]:
            z = [c for d,c in values[p].items() if d!=t and (name!='annual' or annual[d]==annual[t])]
            assert len(z)==int(v['n_'+name])
            if z:
                assert F(v[name])==median(z)
            else:
                assert v[name]==''
                missing[name].append((t,o))
    assert not needed and len(missing['global'])==7
    assert {o for d,o in missing['global']}=={'473201200018577'}
    assert missing['global']==missing['repeat']
    assert set(missing['annual'])==set(missing['global'])|{(59709,'473201200006253')}
    print('OK: 3,815 date-pairs, 3,743 leave-day-out colours, 14 accepted PS1 objects.')


if __name__=='__main__':
    check()
