"""Exact shared-order test on five spectral windows. No q/u simultaneity assumed."""
from csv import DictReader,DictWriter
from fractions import Fraction
from itertools import product
from math import isqrt
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
K = 10**28   # one percentage point, decimal data as published in the local table
BANDS = (5000,5500,5800,6200,6500)
SIGNS = [(1,)+s for s in product((1,-1),repeat=4)]
TESTS = ('e05','e10','e20','e30','e50','r1','r2','r3')
M = range(5)


def fixed(s):
    x = Fraction(s)*100*K
    assert x.denominator==1
    return x.numerator


def table():
    with (ROOT/'data/stokes-observed.csv').open() as f:
        spec = [r for r in DictReader(f) if r['band']=='5000-7000']
    data = {}
    with (ROOT/'data/stokes-spectra.csv').open() as f:
        for r in DictReader(f):
            i = int(r['idx'])
            assert r['date']==spec[i]['date'] and r['ut']==spec[i]['ut']
            if r['n']=='500':
                continue
            b = BANDS.index(int(r['lo']))
            assert b not in data.setdefault(i,{})
            data[i][b] = r
    assert all(len(a)==5 for a in data.values())
    return spec,data


def samples(spec,data):
    yield 'all',list(data)
    yield 'omit184',[i for i in data if i!=184]
    ranked = sorted(data,key=lambda i:(max(Fraction(r['rms_'+a]) for r in data[i].values()
                                           for a in ('q','u')),i))
    yield 'quiet',sorted(ranked[:len(ranked)*95//100])
    for c in range(1,11):
        yield 'c'+str(c),[i for i in data if int(spec[i]['cycle'])==c]
    yield 'march',[i for i in data if spec[i]['date'].startswith('2010-03-')]


def vectors(data,axis):
    v,s = {},{}
    for i,d in data.items():
        v[i] = tuple(fixed(d[b][axis]) for b in M)
        # A stress test, not an error distribution. Round 1.26*rms/sqrt(n) up.
        def scale(r):
            m = 126*fixed(r['rms_'+axis])
            return isqrt(m*m//(10000*int(r['n'])))+1
        s[i] = tuple(scale(d[b]) for b in M)
    return v,s


def optimal(v):
    """Twice minimax error, one feasible permutation, length of a worst suffix."""
    todo = list(v)
    order,need,bottleneck = [],0,0
    while todo:
        low = list(map(min,zip(*(v[i] for i in todo))))
        gap,i = min((max(x-y for x,y in zip(v[j],low)),j) for j in todo)
        if gap>need:
            need,bottleneck = gap,len(todo)
        order.append(i)
        todo.remove(i)
    return need,order,bottleneck


def pack(v,err):
    """Disjoint contradictory cycles. Discard sources, remove a cycle, repeat."""
    hi = {i:tuple(a+b for a,b in zip(v[i],err[i])) for i in v}
    lo = {i:tuple(a-b for a,b in zip(v[i],err[i])) for i in v}
    todo = set(v)
    by = [sorted(v,key=lambda i:(-hi[i][b],-i)) for b in M]
    stack,pos,cycles = [],{},[]
    while todo:
        if not stack:
            i = min(todo)
        else:
            i = stack[-1]
        if i not in pos:
            pos[i]=len(stack)
            stack.append(i)
        for col in by:
            while col[-1] not in todo:
                col.pop()
        margin,j = max((lo[i][b]-hi[col[-1]][b],col[-1]) for b,col in enumerate(by))
        if margin<=0:
            todo.remove(i)
            del pos[i]
            stack.pop()
        elif j in pos:
            cycle = stack[pos[j]:]
            cycles.append(cycle)
            del stack[pos[j]:]
            todo.difference_update(cycle)
            for k in cycle:
                del pos[k]
        else:
            pos[j] = len(stack)
            stack.append(j)
    return cycles


def evaluate(spec,data):
    for axis in ('q','u'):
        raw,scale = vectors(data,axis)
        errors = {t:{i:tuple(int(t[1:])*a if t[0]=='r' else int(t[1:])*K//100
                              for a in scale[i]) for i in data} for t in TESTS}
        for sample,ids in samples(spec,data):
            counts = {t:len(ids) for t in TESTS}
            best = None
            for signs in SIGNS:
                orient = ''.join('p' if a==1 else 'm' for a in signs)
                v = {i:tuple(a*b for a,b in zip(raw[i],signs)) for i in ids}
                need,order,k = optimal(v)
                record = dict(axis=axis,sample=sample,pattern=orient,
                              gap=str(need),order=' '.join(map(str,order)),suffix=k)
                if best is None or need<best[0]:
                    best = need,orient
                for t,e in errors.items():
                    cycles = pack(v,e)
                    counts[t] = min(counts[t],len(cycles))
                    record[t]=' '.join('/'.join(map(str,c)) for c in cycles)
                yield 'chromatic-proof',record
            yield 'chromatic',dict(axis=axis,sample=sample,n=len(ids),pattern=best[1],
                                   tolerance=best[0]/(2*K),**counts)


def export():
    rows = {'chromatic':[], 'chromatic-proof':[]}
    for key,r in evaluate(*table()):
        rows[key].append(r)
    for key,batch in rows.items():
        with (ROOT/'data'/(key+'.csv')).open('w',newline='') as f:
            w = DictWriter(f,fieldnames=batch[0],lineterminator='\n')
            w.writeheader()
            w.writerows(batch)
        print(key,len(batch))


if __name__=='__main__':
    export()
