"""Certify signed supports of all colour fits, without running any optimiser."""
import sys
from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path

sys.dont_write_bytecode = True
sys.path.insert(0,str(Path(__file__).resolve().parent))
from check_night_plane import PLANES, read, measurements, check, case


def linear(A,b):
    """Small nonsingular Schur complement, exact forward and back substitution."""
    n = len(b)
    rows = [list(row)+[value] for row,value in zip(A,b)]
    for j in range(n):
        k = next(i for i in range(j,n) if rows[i][j])
        rows[j],rows[k] = rows[k],rows[j]
        for i in range(j+1,n):
            if rows[i][j]:
                t = rows[i][j]/rows[j][j]
                for k in range(j+1,n+1):
                    rows[i][k] -= t*rows[j][k]
    x = [F(0)]*n
    for j in reversed(range(n)):
        x[j] = (rows[j][-1]-sum(rows[j][k]*x[k] for k in range(j+1,n)))/rows[j][j]
    return x


def witness(report,frames,positions,observed):
    order = sorted(observed,key=lambda z:(frames.index(z[0]),z[1]))
    indices = list(map(int,report['basis'].split()))
    n = 3*(len(frames)-1)+1
    assert len(indices)==len(set(map(abs,indices)))==n+len(positions)
    assert all(1<=abs(i)<=len(order) for i in indices)
    anchors,rows,values,links = {},[],[],[]
    signs = {order[abs(i)-1]:1 if i>0 else -1 for i in indices}
    def row(key):
        e,o = key
        v = [F(0)]*n
        if e!=frames[0]:
            j = 3*(frames.index(e)-1)
            v[j:j+3] = positions[o]
        v[-1] = signs[key]*(observed[key][1] if report['unit']=='catalogue' else F(1))
        return v
    # Remove each star's intercept by differencing the active equations for it.
    for key in signs:
        _,o = key
        if o not in anchors:
            anchors[o] = key
            continue
        ref = anchors[o]
        links.append((key,ref))
        rows.append([a-b for a,b in zip(row(key),row(ref))])
        values.append(observed[key][0]-observed[ref][0])
    assert anchors.keys()==positions.keys() and len(rows)==n
    p = linear(rows,values)
    assert p[-1]==F(report['exact'])>0
    dual = linear(list(zip(*rows)),[F(0)]*(n-1)+[F(1)])
    weights = defaultdict(F)
    for w,(obs,ref) in zip(dual,links):
        weights[obs] += w
        weights[ref] -= w
    assert all(signs[k]*w>=0 for k,w in weights.items())
    cert = {('weight',e,o):w for (e,o),w in weights.items() if w}
    for j,e in enumerate(frames[1:]):
        for i,name in enumerate(PLANES):
            cert[name,e,''] = p[3*j+i]
    for o,key in anchors.items():
        cert['star',o,''] = observed[key][0]-sum(a*b for a,b in zip(row(key),p))
    return cert


def main():
    reports,cols,values = {},{},{}
    for r in read('palette'):
        key = case(r)+(r['policy'],)
        assert key not in reports
        reports[key] = r
    for r in read('field-colour'):
        key = r['mjd'],r['band'],r['oid']
        assert key not in cols
        cols[key] = r
    coeff = {r['expid']:F(r['clrcoeff']) for r in read('dense-observed')}
    count, maxima = 0, defaultdict(F)
    for k,frames,positions,observed in measurements():
        spread = defaultdict(F)
        for o in positions:
            es = [e for e in frames if (e,o) in observed]
            for a,b in combinations(es,2):
                scale = observed[a,o][1]+observed[b,o][1] if k[-1]=='catalogue' else 2
                spread[o] = max(spread[o],abs(coeff[a]-coeff[b])/scale)
        for policy in ('global','annual','repeat','ps1'):
            key = k+(policy,)
            r = reports.pop(key)
            r.update(frames=len(frames),sources=len(positions),readings=len(observed))
            adj = {}
            for (e,o),(mag,err) in observed.items():
                row = cols[k[:2]+(o,)]
                c = row[policy] or row['global'] or row['ps1']
                adj[e,o] = (mag+coeff[e]*F(c),err)
            cert = witness(r,frames,positions,adj)
            values[key] = check(r,cert,frames,positions,adj)
            count += len(adj)
            if policy!='global':
                bound = F(0)
                for o in positions:
                    row = cols[k[:2]+(o,)]
                    base = F(row['global'] or row['ps1'])
                    bound = max(bound,spread[o]*abs(F(row[policy] or base)-base))
                assert abs(values[key]-values[k+('global',)])<=bound
                ix = policy,k[-1],k[1]
                maxima[ix] = max(maxima[ix],bound)
    assert not reports and len(values)==4464 and count==143056
    for (day,b,sample,unit,p),radius in values.items():
        if sample=='all':
            assert radius>=values[day,b,'controls',unit,p]
    for policy,limits in {'annual':(405303,215503,29254,15198),
                          'repeat':(251253,125184,17668,7860),
                          'ps1':(496244,663029,36672,46587)}.items():
        for j,ceiling in enumerate(limits):
            v = maxima[policy,'mag' if j<2 else 'catalogue','gr'[j%2]]
            assert ceiling-1<v*(10**9 if j<2 else 10**6)<=ceiling
    print('OK:',len(values),'exact colour-fit certificates,',count,'residual bounds.')


if __name__=='__main__':
    main()
