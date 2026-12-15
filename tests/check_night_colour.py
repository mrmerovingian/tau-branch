"""Reverse the flux axes and verify every claimed optimum in night-colour.csv."""
from csv import DictReader
from decimal import Decimal as D, localcontext
from fractions import Fraction as Q
from hashlib import sha256
from math import cos, hypot, radians
from pathlib import Path

DATA = Path(__file__).resolve().parents[1]/'data'
CENTRES = {'J1028+2351': (157.09521,23.85716), 'J1053+3024': (163.35587,30.40538)}
FIELDS = {'target': ['g','ge','r','re'], 'matched': ['match_g','ge','match_r','re'],
          'control': ['ref_g','ref_ge','ref_r','ref_re']}
UNIT = 10**12


def read(name):
    with (DATA/(name+'.csv')).open(encoding='utf-8') as f:
        return list(DictReader(f))


def check_pairs():
    src = (DATA/'epochs-days.csv').read_text(encoding='utf-8')
    assert sha256(src.encode()).hexdigest() == 'aa0848a75133ed2899657a6e5207b47f45920b271287d8e5aab866b02e9041de'
    days = {(r['name'],r['day'],r['band']):r for r in DictReader(src.splitlines()) if r['mag']}
    expected = {(n,d) for n,d,b in days if b=='g' and (n,d,'r') in days}
    pairs = read('night-colour-pairs')
    assert len(pairs) == len(expected) == 443
    obs = {(r['oid'],r['expid']):r for r in read('epochs-observed') if int(r['catflags'])==0}
    # All archived comparison objects, sorted by tangent-plane distance.
    catalogue = {r['oid']:r for r in read('epochs-catalogue')}
    ids = {oid for oid,_ in obs}
    def position(oid):
        return tuple(float(catalogue[oid][c]) for c in ['ra','dec'])
    def distance(o,p):
        x,y = position(o)
        return 3600*hypot((x-p[0])*cos(radians(p[1])),y-p[1])
    refs = {}
    for name,p in CENTRES.items():
        g,r = [sorted((o for o in ids if catalogue[o]['name']==name and
                       catalogue[o]['filtercode']=='z'+band and distance(o,p)>10),
                      key=lambda o:distance(o,p)) for band in 'gr']
        assert len(g)==len(r)==3
        i,j = min((i,j) for i,a in enumerate(g,1) for j,b in enumerate(r,1)
                  if distance(b,position(a)) < .3)
        assert (i,j) == ((1,3) if name.startswith('J1028') else (1,2))
        refs[name] = dict(g=(g[i-1],i),r=(r[j-1],j))
    for pair in pairs:
        name,day = pair['name'],pair['day']
        expected.remove((name,day))
        times = []
        for band in 'gr':
            row = days[name,day,band]
            oid,i = refs[name][band]
            assert (oid,row['expid']) == (pair['oid_'+band],pair['exp_'+band])
            obj = obs[oid,row['expid']]
            times.append(Q(row['mjd']))
            assert abs(times[-1]-Q(obj['mjd'])-Q(obj['exptime'])/172800) < Q('2e-11')
            shift = sum(Q(row['c'+str(j)]) for j in (1,2,3) if i!=j)/2
            assert Q(pair['match_'+band])+shift == Q(row['raw'])
            assert Q(pair['ref_'+band])+shift == Q(obj['mag'])
            assert pair['ref_'+band+'e'] == obj['magerr']
            assert pair[band] == row['mag'] and pair[band+'e'] == row['err']
        assert Q(pair['dt_min']) == 1440*abs(times[0]-times[1])
    assert not expected
    return pairs


def boundary(m):
    # Check against an independent high-precision exponential. All endpoints
    # are far enough from integer ticks that the last decimals do not matter.
    t = (D(20)-m)*D('.4')*D(10).ln()
    v = t.exp()*UNIT
    assert D('1e-30') < v-int(v) < 1-D('1e-30')
    return int(v)


def check_upper(rect,best):
    # With G = p R + q, p>0, bind the lower G intercept of each possible
    # anchor. Count intervals at all starts, preserving simultaneous contacts.
    possible = 0
    for x,_,_,y in rect:
        events = {}
        for j,(u,v,w,z) in enumerate(rect):
            pos = [(u-x,z-y),(x-v,y-w)]  # d <= p*c
            if any(c<=0 and d>=0 and (c or d) for d,c in pos):
                continue
            left = max([Q(0)]+[Q(d,c) for d,c in pos if c>0 and d>0])
            right = min([Q(d,c) for d,c in pos if c<0], default=None)
            if right is not None and right < left:
                continue
            events.setdefault(left,[0,0])[0] |= 1 << j
            if right is not None:
                events.setdefault(right,[0,0])[1] |= 1 << j
        mask = 0
        for k in sorted(events):
            start,end = events[k]
            mask |= start
            n = bin(mask).count('1')
            assert n <= best
            if n == best:
                possible |= mask
            mask &= ~end
    assert possible
    return possible


def verify(pairs):
    results = read('night-colour')
    keys = {(n,s,t,k,e) for n in CENTRES for s in FIELDS for t in (0,60,30)
            for k in (1,2) for e in (D(0),D('.05'))}
    assert len(results)==len(keys)==72
    for result in results:
        name,series = result['name'], result['series']
        cap,k,e = int(result['minutes']),int(result['k']),D(result['sys'])
        keys.remove((name,series,cap,k,e))
        sample = [p for p in pairs if p['name']==name and (not cap or D(p['dt_min'])<=cap)]
        assert len(sample)==int(result['n'])
        a,b = Q(result['a_exact']),Q(result['b_exact'])
        assert a>0 and float(a)==float(result['a']) and float(b)==float(result['b'])
        best = int(result['covered'])
        misses,rect = [],[]
        for p in sample:
            g,ge,r,re = [D(p[t]) for t in FIELDS[series]]
            l,h = boundary(g+ge*k+e), boundary(g-ge*k-e)+1
            u,v = boundary(r+re*k+e), boundary(r-re*k-e)+1
            rect.append((l,h,u,v))
            if u+1 <= a*(h-1)+b*UNIT and a*(l+1)+b*UNIT <= v-1:
                continue
            assert u > a*h+b*UNIT or a*l+b*UNIT > v
            misses.append(p['day'])
        assert '|'.join(misses)==result['excluded']
        assert len(misses)==int(result['drop'])==len(sample)-best
        if best < len(sample):
            possible = check_upper(rect,best)
            if series=='target' and k==1 and e and not cap:
                inner = [(l+1,h-1,u+1,v-1) for l,h,u,v in rect]
                assert check_upper(inner,best)==possible
                absent = [p['day'] for j,p in enumerate(sample) if not (possible >> j) & 1]
                assert absent == (['58591','58784','60600'] if name.startswith('J1028')
                                  else ['59184','59937','60064','60081'])
                print(name,'omitted in every optimum:',absent)
    assert not keys


if __name__ == '__main__':
    with localcontext() as ctx:
        ctx.prec = 70
        verify(check_pairs())
    print('443 ZTF pairs, 72 rational witnesses and all exclusion counts verified')
