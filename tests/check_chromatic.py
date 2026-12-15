"""Independent verification of 448 exact order certificates and disjoint cycles."""
import csv
from fractions import Fraction as Q
from itertools import product
from math import isqrt
from pathlib import Path

ROOT=Path(__file__).resolve().parents[1]
UNIT=10**28
B=range(5)


def read(name):
    with (ROOT/'data'/(name+'.csv')).open() as stream:
        return list(csv.DictReader(stream))


def pp(s):
    a = Q(s)*100*UNIT
    assert a.denominator==1
    return int(a)


def width(r,a):
    y2=Q((126*pp(r['rms_'+a]))**2,10000*int(r['n']))
    return 1+isqrt(int(y2))


def compatible(points,tol):
    # Construct an order from interval constraints via a linear extension.
    lo={i:[x-t for x,t in zip(v,tol[i])] for i,v in points.items()}
    hi={i:[x+t for x,t in zip(v,tol[i])] for i,v in points.items()}
    left=set(lo)
    low=[-1000*UNIT]*5
    while left:
        cut=[min(hi[j][b] for j in left) for b in B]
        ready={i for i in left if all(lo[i][b]<=cut[b] for b in B)}
        if not ready:
            return False
        for i in sorted(ready):
            low=list(map(max,zip(low,lo[i])))
            assert all(low[b]<=hi[i][b] for b in B)
        left-=ready
    return True


spec=[r for r in read('stokes-observed') if r['band']=='5000-7000']
rows={}
for r in read('stokes-spectra'):
    if int(r['n'])<500:
        rows.setdefault(int(r['idx']),[]).append(r)
for d in rows.values():
    d.sort(key=lambda r:int(r['lo']))
    assert [r['lo'] for r in d]==['5000','5500','5800','6200','6500']
quiet=sorted(rows,key=lambda i:(max(pp(r['rms_'+a]) for r in rows[i] for a in 'qu'),i))
samples={'all':set(rows),'quiet':set(quiet[:367]),'omit184':set(rows)-{184},
         'march':{i for i in rows if spec[i]['date'].startswith('2010-03-')}}
for n in range(1,11):
    samples['c'+str(n)]={i for i in rows if int(spec[i]['cycle'])==n}
proof=read('chromatic-proof')
summary=read('chromatic')
assert len(proof)==448 and len(summary)==28
assert {(r['axis'],r['sample']) for r in summary}==set(product('qu',samples))
tests=list(summary[0])[5:]
for a in 'qu':
    nums={i:[pp(r[a]) for r in d] for i,d in rows.items()}
    sigma={i:[width(r,a) for r in d] for i,d in rows.items()}
    err={t:{i:([int(t[1:])*UNIT//100]*5 if t[0]=='e' else
               [e*int(t[1]) for e in sigma[i]]) for i in rows} for t in tests}
    for res in (r for r in summary if r['axis']==a):
        key=res['sample']
        ids=samples[key]
        assert int(res['n'])==len(ids)
        certs=[r for r in proof if r['axis']==a and r['sample']==key]
        assert {r['pattern'] for r in certs}=={'p'+''.join(t) for t in product('pm',repeat=4)}
        sizes={t:[] for t in tests}
        minimum=min(int(c['gap']) for c in certs)
        assert float(res['tolerance'])==float(Q(minimum,2*UNIT))
        for c in certs:
            p=c['pattern']
            v={i:[x if sign=='p' else -x for x,sign in zip(nums[i],p)] for i in ids}
            perm=list(map(int,c['order'].split()))
            assert set(perm)==ids and len(perm)==len(ids)
            gap=int(c['gap'])
            if p==res['pattern']:
                assert gap==minimum
            # Upper certificate: no backward difference exceeds the claimed gap.
            for b in B:
                peak=-1000*UNIT
                for i in perm:
                    peak=max(peak,v[i][b])
                    assert peak-v[i][b]<=gap
            # Lower certificate: every possible first member of this subset
            # would precede one too far below it for a smaller tolerance.
            tail=perm[-int(c['suffix']):]
            floor=[min(v[i][b] for i in tail) for b in B]
            assert all(any(v[i][b]-floor[b]>=gap for b in B) for i in tail)
            for t in tests:
                used=set()
                cycles=c[t].split()
                sizes[t].append(len(cycles))
                for cycle in cycles:
                    seq=list(map(int,cycle.split('/')))
                    assert len(seq)==len(set(seq))>=2 and not used.intersection(seq)
                    used.update(seq)
                    for i,j in zip(seq,seq[1:]+seq[:1]):
                        assert any(v[i][b]-v[j][b]>err[t][i][b]+err[t][j][b] for b in B)
                if not cycles and t.startswith('e'):
                    assert gap<=2*int(t[1:])*UNIT//100
                if not cycles and t.startswith('r') and sizes[t].count(0)==1:
                    assert compatible(v,err[t])
        assert all(min(sizes[t])==int(res[t]) for t in tests)
        if key=='all':
            assert int(res['e10'])==73 and int(res['r3'])==0
            print(a,'minimum uniform error',res['tolerance'],'at twice the scale',res['r2'])
print('448 sign orders checked, 28 samples, 8 budgets each. Zero bounds have feasible orders.')
