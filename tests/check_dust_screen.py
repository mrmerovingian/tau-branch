"""Independent enclosures and order tests. Pure Python, no network."""
import csv
from collections import defaultdict
from decimal import Decimal as D, localcontext
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, product
from math import comb, isclose, sqrt
from pathlib import Path

BASE = Path(__file__).resolve().parents[1]/'data'
OBJECT = {'J1028+2351': (8.29, .174, -1.8, 57103, 58937),
          'J1053+3024': (8.76, .249, -1.96, 58141, 58514)}
LABELS = ('all','target','matched','control')
TICK = 10**24


def table(name):
    with (BASE/(name+'.csv')).open(encoding='utf-8') as f:
        return list(csv.DictReader(f))


def check_scales():
    sizes = table('dust-screen-size')
    assert len(sizes)==len(OBJECT)
    for row in sizes:
        lg,z,ell,t2,t3 = OBJECT[row['name']]
        lum = 1.4e37*10**lg * 10**ell
        lightday = 299792458*86400
        r = 24.5*(lum/1e44)**.608
        v = sqrt(1.3271244e20*10**lg/(r*lightday))
        t = r*lightday/v/(365.25*86400)
        dt = (t3-t2)/(1+z)/365.25
        for field,x in zip(list(row)[1:], (z,lg,ell,lum,r,v/1e3,t,dt,dt/t)):
            assert isclose(float(row[field]),x,rel_tol=1.e-12)


def coefficient(z,rv,lambda10):
    y = F(100000)*(1+F(str(z)))/lambda10-F('1.82')
    a = [100000,17699,-50447,-2427,72085,1979,-77530,32999]
    b = [0,141338,228305,107233,-538434,-62251,530260,-209002]
    return sum((u+v/F(rv))*y**i for i,(u,v) in enumerate(zip(a,b)))/100000


@lru_cache(None)
def tick_flux(m):
    return int(((20-m)*D('.4')*D(10).ln()).exp()*TICK)


def power(x,q):
    if x<=0:
        return 0
    assert 1<=x<128*TICK
    return int(((D(x)/TICK).ln()*q).exp()*TICK)


def incompatible(boxes,q):
    # Select only necessary inequalities. Dropping boxes weakens the exclusion.
    low = [(rh,gl) for gl,gh,rl,rh in boxes]
    high = [(rl,gh) for gl,gh,rl,rh in boxes]
    low = {(x,y) for x,y in low if not any(u<x and v>=y for u,v in low)}
    high = {(x,y) for x,y in high if not any(u>x and v<=y for u,v in high)}
    coords = {x for x,_ in low|high}

    @lru_cache(None)
    def xvals(h):
        return {x:power(x-h,q) for x in coords}

    def exclude(left,right):
        # c times the largest possible difference of powers must exceed
        # the measured difference of G. Slopes compared by cross products.
        a,b = xvals(left),xvals(right)
        ln,ld = 0,1
        un,ud = 1,0
        for u,v in high:
            if b[u]-2>0 and un*(b[u]-2)>ud*v:
                un,ud = v,b[u]-2
            for x,y in low:
                values = a if x>u else b
                dx = values[x]-values[u]+4
                dy = y-v
                if dx==0 and dy>0:
                    return True
                if dx>0 and dy*ld>ln*dx:
                    ln,ld = dy,dx
                if dx<0 and -dy*ud<un*(-dx):
                    un,ud = -dy,-dx
                if un<=0 or ln*ud>ld*un:
                    return True
        return False

    stack = [(0,min(x for x,_ in low))]
    while stack:
        l,r = stack.pop()
        if not exclude(l,r):
            j = (l+r)//2
            assert l<j<r
            stack += [(l,j),(j,r)]
    return True


def check_colour(row,pairs):
    z = OBJECT[row['name']][1]
    kg,kr = (coefficient(z,row['rv'],x) for x in (47835,64171))
    for key,t in [('kg',kg),('kr',kr),('q',kg/kr)]:
        assert abs(float(row[key])-float(t))<1.e-14
    q = D((kg/kr).numerator)/D((kg/kr).denominator)
    assert 1<q<2
    hg,hr,c = (D(row[key]) for key in ('hg','hr','c'))
    assert hg>=0 and hr>=0 and c>0
    h = int(hr*TICK)
    assert D(h)==hr*TICK
    k = int(row['k'])
    minutes = int(row['minutes'])
    lo,hi = D(row['lo']),D(row['hi'])
    assert lo==hi==0 or hi-lo==D('.000125')
    boxes = []
    for dt,entries in pairs:
        if minutes and dt>minutes:
            continue
        def box(extra,out):
            return tuple(tick_flux(m-s*(k*e+extra)) + out*s*2
                         for _,_,m,e in entries for s in (-1,1))
        gl,gh,rl,rh = box(hi,-1)
        assert rh>h
        assert hg*TICK+c*(power(rh-h,q)-2) > gl
        assert hg*TICK+c*(power(rl-h,q)+2) < gh
        boxes.append(box(lo,1))
    assert hi==0 or incompatible(boxes,q)


def exact(x):
    y = x*TICK
    assert int(y)==y
    return int(y)


def turn(row,obs):
    # Independent dynamic program on the finite set of attainable levels.
    s = 1 if row['shape']=='cloud' else -1
    k = int(row['k'])
    tol = TICK//20
    data = [(b,exact(s*m-k*e),exact(s*m+k*e)) for _,b,m,e in obs]
    levels = {b:sorted({l-tol for band,l,h in data if b==band}) for b in 'gr'}

    def prefix(data):
        cap = {b:[0]*len(levels[b]) for b in levels}
        start = {'g':-100*TICK,'r':-100*TICK}
        bound = 0
        yield 0,0
        for b,lo,hi in data:
            bound = max(bound,start[b]-hi)
            start[b] = max(start[b],lo)
            t = cap[b]
            for i,v in enumerate(levels[b]):
                if lo-tol<=v<=hi+tol:
                    t[i] += 1
                elif v>hi+tol:
                    t[i] = max(t[i],t[i-1])
            yield bound,cap['g'][-1]+cap['r'][-1]

    f = list(prefix(data))
    g = list(prefix(reversed(data)))[::-1]
    bound = min(max(x[0],y[0]) for x,y in zip(f,g))
    at = sum(t<D(row['split']) for t,_,_,_ in obs)
    assert len(data)==int(row['n'])
    assert bound==max(f[at][0],g[at][0])==exact(D(2)*D(row['extra']))
    assert int(row['drop'])==len(data)-max(x[1]+y[1] for x,y in zip(f,g))


@lru_cache(None)
def binom(n,k):
    return 1-F(sum(comb(n,i) for i in range(k)),2**n)


def check_sign(series):
    results = table('dust-screen-sign')
    count = 0
    for (name,label),obs in series.items():
        for step in (1,7):
            pool = []
            for width in (60,100,180):
                contrasts = []
                for band in 'gr':
                    buckets = defaultdict(list)
                    before = -100
                    for t,b,m,e in obs:
                        if band==b and int(t)>=before+step:
                            before = int(t)
                            buckets[before-before%width].append(m)
                    for a,b in combinations(sorted(buckets),2):
                        dif = [y-x for x,y in zip(buckets[a],buckets[b])]
                        n = len(dif)
                        if n>=6:
                            count += 2
                            ks = [sum(sign*d>D('.1') for d in dif) for sign in (-1,1)]
                            contrasts.append((a,b,band,n,ks))
                pool.extend((width,x,y) for x in contrasts for y in contrasts if x[1]<y[0])
            for i,shape in enumerate(('cloud','gap')):
                row, = [r for r in results if (r['name'],r['series'],int(r['stride']),r['shape'])==
                        (name,label,step,shape)]
                p = min(max(binom(x[3],x[4][i]),binom(y[3],y[4][1-i])) for w,x,y in pool)
                assert float(p)==float(row['p_raw'])
                chosen = [max(binom(x[3],x[4][i]),binom(y[3],y[4][1-i])) for w,x,y in pool
                          if [str(j) for j in [w,*x[:2],*y[:2],x[2],y[2],x[3],x[4][i],y[3],y[4][1-i]]]
                          == [row[j] for j in 'width b1 b2 b3 b4 band12 band34 n12 k12 n34 k34'.split()]]
                assert chosen==[p]
    assert len(results)==32
    assert count==14638
    for row in results:
        assert int(row['tests'])==count
        assert float(row['p_adj'])==min(1.,count*float(row['p_raw']))


def main():
    check_scales()
    days = {(r['name'],r['day'],r['band']): r for r in table('epochs-days') if r['mag']}
    series,pairs = defaultdict(list),defaultdict(list)
    for (name,d,b),r in days.items():
        series[name,'all'].append((D(r['mjd']),b,D(r['mag']),D(r['err'])))
    for r in table('night-colour-pairs'):
        n = r['name']
        for label,mag,err in [('target','',''),('matched','match_',''),('control','ref_','ref_')]:
            obs = []
            for b in 'gr':
                d = days[n,r['day'],b]
                assert d['expid']==r['exp_'+b] and d['mag']==r[b] and d['err']==r[b+'e']
                obs.append((D(d['mjd']),b,D(r[mag+b]),D(r[err+b+'e'])))
            series[n,label].extend(obs)
            pairs[n,label].append((D(r['dt_min']),obs))
    assert [len(series[n,'all']) for n in OBJECT]==[661,776]
    assert [len(pairs[n,'target']) for n in OBJECT]==[202,241]
    for obs in series.values():
        obs.sort()
    colours = table('dust-screen')
    assert {(r['name'],r['series'],int(r['minutes']),int(r['k']),r['rv']) for r in colours}==set(
        product(OBJECT,LABELS[1:],(0,30,60),(1,2),('2.5','3.1','5.5')))
    assert len(colours)==108
    for r in colours:
        check_colour(r,pairs[r['name'],r['series']])
    print('108 extinction enclosures OK')
    rows = table('dust-screen-turn')
    assert len(rows)==64
    for r in rows:
        turn(r,series[r['name'],r['series']])
    print('64 turn limits and deletion optima OK')
    check_sign(series)
    print('32 signed searches OK')


if __name__=='__main__':
    with localcontext() as ctx:
        ctx.prec = 60
        main()
