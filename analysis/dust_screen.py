"""Selective extinction, a single transit and a signed ordering test. No network."""
from collections import defaultdict
from decimal import Decimal as D, localcontext
from fractions import Fraction
from functools import lru_cache
from itertools import combinations
from math import comb, inf, sqrt
from pathlib import Path
import csv

DATA = Path(__file__).resolve().parents[1]/'data'
MASS = {'J1028+2351': 8.29, 'J1053+3024': 8.76}
BANDS = {'g':4783.50, 'r':6417.10}
FIELD = {'target': ('',''), 'matched': ('match_',''), 'control': ('ref_','ref_')}
ERR = D('.05')


def read(key):
    with (DATA/(key+'.csv')).open(encoding='utf-8') as f:
        return list(csv.DictReader(f))


def write(suffix, rows):
    rows = list(rows)
    with (DATA/('dust-screen'+suffix+'.csv')).open('w',newline='',encoding='utf-8') as f:
        out = csv.DictWriter(f,fieldnames=rows[0],lineterminator='\n')
        out.writeheader()
        out.writerows(rows)
    print(suffix or 'colour', len(rows))


def k_ccm(wavelength,z,rv):
    x = 1e4*(1+z)/wavelength
    assert 1.1 < x < 3.3
    a = [1,.17699,-.50447,-.02427,.72085,.01979,-.77530,.32999]
    b = [0,1.41338,2.28305,1.07233,-5.38434,-.62251,5.30260,-2.09002]
    return sum((u+v/rv)*(x-1.82)**j for j,(u,v) in enumerate(zip(a,b)))


def size(name,spec):
    z = float(spec['z'])
    lg, le = MASS[name],float(spec['log1'])
    L = 1.26e38*10**(lg+le)/9
    r = 24.5*(L/1e44)**.608
    c = 299792.458
    vel = sqrt(1.3271244e11*10**lg/(c*86400*r))
    t = r*c/vel/365.25
    dt = (int(spec['mjd3'])-int(spec['mjd2']))/((1+z)*365.25)
    return dict(name=name,z=z,logM=lg,logEdd=le,L5100=L,r_ld=r,v_kms=vel,
                t_yr=t,return_yr=dt,reach=dt/t)


def flux(m):
    return 10**(.4*(20-m))


def fronts(points,k):
    # Lower constraints: larger G^- and smaller R^+ are stronger. A common
    # extra uncertainty scales both coordinates without changing this order.
    lows = sorted((flux(r-k*re),-flux(g+k*ge)) for g,r,ge,re in points)
    highs = sorted((-flux(r+k*re),flux(g-k*ge)) for g,r,ge,re in points)
    lo,hi = [],[]
    for r,g in lows:
        if not lo or -g > lo[-1][1]:
            lo.append((r,-g))
    for r,g in highs:
        if not hi or g < hi[-1][1]:
            hi.append((-r,g))
    return lo,hi


def feasible(front,q,extra):
    """Cover the full background interval by exclusions or find a valid curve."""
    assert q > 1
    scale = 10**(.4*extra)
    lo = [(r*scale,g/scale) for r,g in front[0]]
    hi = [(r/scale,g*scale) for r,g in front[1]]
    limit = lo[0][0]
    if any(r<=u and g>=v for r,g in lo for u,v in hi):
        # Distinct coordinates in these data. Strict equality on both axes
        # would need separate handling.
        assert not any(r==u and g==v for r,g in lo for u,v in hi)
        return None

    def slopes(h):
        a = [(max(0,r-h)**q,g) for r,g in lo]
        b = [(max(0,r-h)**q,g) for r,g in hi]
        low = max((((g-v)/(r-u) if r>u else inf) for r,g in a for u,v in b
                   if g>v),default=0.)
        high = min((v/u for u,v in b if u>0),default=inf)
        for r,g in a:
            for u,v in b:
                if u > r:
                    high = min(high,(v-g)/(u-r))
        if low < high and h < limit:
            c = (low+high)/2 if high < inf else low+1
            bottom = max(0.,max(g-c*r for r,g in a))
            top = min(v-c*u for u,v in b)
            assert bottom <= top and c > 0
            return low,high,((bottom+top)/2,h,c)
        return low,high,None

    low,_,example = slopes(0.)
    if example:
        return example
    _,high,_ = slopes(limit)
    stack = [(0.,limit,low,high)]
    while stack:
        a,b,l,u = stack.pop()
        # Both extrema of the permitted slope interval are increasing in h.
        if l > u:
            continue
        mid = (a+b)/2
        assert a < mid < b
        lm,um,example = slopes(mid)
        if example:
            return example
        stack.extend(((mid,b,lm,u),(a,mid,l,um)))
    return None


def bracket(front,q):
    example = feasible(front,q,0)
    if example:
        return 0.,0.,example
    low,high = 0,4096
    example = feasible(front,q,high/8000)
    assert example
    while high-low>1:
        mid = (low+high)//2
        candidate = feasible(front,q,mid/8000)
        if candidate:
            high,example = mid,candidate
        else:
            low = mid
    return low/8000,high/8000,example


def colour(name,z,pairs):
    for series,(mag,err) in FIELD.items():
        for minutes in (0,60,30):
            rows = [tuple(float(r[k]) for k in (mag+'g',mag+'r',err+'ge',err+'re'))
                    for r in pairs if not minutes or D(r['dt_min'])<=minutes]
            for k in (1,2):
                frontier = fronts(rows,k)
                for rv in (2.5,3.1,5.5):
                    kg,kr = (k_ccm(w,z,rv) for w in BANDS.values())
                    q = kg/kr
                    low,high,(hg,hr,c) = bracket(frontier,q)
                    yield dict(name=name,series=series,minutes=minutes,k=k,rv=rv,kg=kg,
                               kr=kr,q=q,lo=low,hi=high,hg=hg,hr=hr,c=c)


def prefix(obs,sign,k):
    # Exact one-sided isotonic feasibility and longest feasible subsequence
    # for both bands, with a common cut in chronological order.
    last = dict(g=D('-Infinity'),r=D('-Infinity'))
    tail = {b:[D('-Infinity')] for b in BANDS}
    extra = D(0)
    result = [(extra,0)]
    for _,band,mag,err in obs:
        lo,hi = sign*mag-k*err,sign*mag+k*err
        extra = max(extra,(last[band]-hi)/2)
        last[band] = max(last[band],lo)
        t = tail[band]
        for j in range(len(t)-1,-1,-1):
            if t[j] <= hi+ERR:
                y = max(t[j],lo-ERR)
                if j+1 == len(t):
                    t.append(y)
                elif y < t[j+1]:
                    t[j+1] = y
        result.append((extra,len(tail['g'])+len(tail['r'])-2))
    return result


def turns(name,series,obs):
    assert all(a[0]<b[0] for a,b in zip(obs,obs[1:]))
    for shape,sign in [('cloud',1),('gap',-1)]:
        for k in (1,2,3,4):
            left = prefix(obs,sign,k)
            right = prefix(obs[::-1],sign,k)[::-1]
            cuts = list(zip(left,right))
            best,j = min((max(u[0],v[0]),j) for j,(u,v) in enumerate(cuts))
            drop = len(obs)-max(u[1]+v[1] for u,v in cuts)
            split = (obs[max(0,j-1)][0]+obs[min(j,len(obs)-1)][0])/2
            yield dict(name=name,series=series,shape=shape,k=k,n=len(obs),extra=best,
                       split=split,drop=drop)


@lru_cache(None)
def tail(n,k):
    return Fraction(sum(comb(n,j) for j in range(k,n+1)), 2**n)


def contrasts(obs,stride,width):
    last = {'g':-100,'r':-100}
    blocks = defaultdict(list)
    for t,band,m,_ in obs:
        day = int(t)
        if day-last[band]>=stride:
            blocks[band,day//width*width].append(m)
            last[band] = day
    for band in BANDS:
        bins = sorted((i,ms) for (b,i),ms in blocks.items() if b==band and len(ms)>=6)
        for (u,a),(v,b) in combinations(bins,2):
            n = min(len(a),len(b))
            # Disjoint pairs by chronological rank. Count guarded declines
            # and rises separately, retaining ties in the denominator.
            counts = [sum(s*(x-y)>2*ERR for x,y in zip(a,b)) for s in (1,-1)]
            yield (u,v,band,n,[(tail(n,k),k) for k in counts])


def significance(datasets):
    count = 0
    selected = []
    for name,series,obs in datasets:
        for stride in (1,7):
            choices = []
            for w in (60,100,180):
                all_pairs = list(contrasts(obs,stride,w))
                count += 2*len(all_pairs)
                for i,shape in enumerate(('cloud','gap')):
                    # The earlier contrast must end before the later starts.
                    # At a fixed cut, minimise the two tails independently.
                    for cut in sorted({a[1] for a in all_pairs}):
                        first = min((a[4][i],a) for a in all_pairs if a[1]<=cut)
                        second = min(((a[4][1-i],a) for a in all_pairs if a[0]>cut),default=None)
                        if second:
                            choices.append((shape,max(first[0][0],second[0][0]),w,first,second))
            for shape in ('cloud','gap'):
                pick = min((v for v in choices if v[0]==shape),default=None)
                if pick:
                    _,p,w,((_,ka),a),((_,kb),b) = pick
                    row = dict(name=name,series=series,shape=shape,stride=stride,width=w,
                               b1=a[0],b2=a[1],b3=b[0],b4=b[1],band12=a[2],band34=b[2],
                               n12=a[3],k12=ka,n34=b[3],k34=kb)
                    selected.append((row,p))
    for row,p in selected:
        yield dict(**row,tests=count,p_raw=float(p),p_adj=float(min(1,count*p)))


def datasets(name,days,pairs):
    index = {(r['day'],r['band']):D(r['mjd']) for r in days}
    yield name,'all',sorted((D(r['mjd']),r['band'],D(r['mag']),D(r['err'])) for r in days)
    for series,(m,e) in FIELD.items():
        yield name,series,sorted((index[r['day'],b],b,D(r[m+b]),D(r[e+b+'e']))
                                 for r in pairs for b in BANDS)


def main():
    days = read('epochs-days')
    pairs = read('night-colour-pairs')
    spec = {r['name']:r for r in read('reactivation-spectra')}
    blocks,curves = [],[]
    for name in MASS:
        rows = [r for r in pairs if r['name']==name]
        blocks.extend(datasets(name,[r for r in days if r['name']==name and r['mag']],rows))
        curves.extend(colour(name,float(spec[name]['z']),rows))
    write('',curves)
    write('-size',(size(n,spec[n]) for n in MASS))
    write('-turn',(r for d in blocks for r in turns(*d)))
    write('-sign',significance(blocks))


if __name__ == '__main__':
    with localcontext() as ctx:
        ctx.prec = 64
        main()
