"""Exact positive-slope line coverage for paired ZTF dates. See notes/night-colour.md."""
from decimal import Decimal as Dec, localcontext
from fractions import Fraction as Q
from math import factorial
from pathlib import Path
import csv

if __package__:
    from .epochs import TARGETS, choose, read, sep, valid
else:
    from epochs import TARGETS, choose, read, sep, valid

DATA = Path(__file__).resolve().parents[1]/'data'
SCALE = 10**12
B = 10**30
LOG = 2302585092994045684017991454684
SERIES = {'target': ('g','r','ge','re'),
          'matched': ('match_g','match_r','ge','re'),
          'control': ('ref_g','ref_r','ref_ge','ref_re')}


def pairs():
    cat = read('epochs-catalogue')
    obs = {(t['oid'],t['expid']):t for t in read('epochs-observed') if valid(t)}
    days = read('epochs-days')
    for name, target in TARGETS.items():
        g, r = (choose(cat,name,band)[1:] for band in 'gr')
        # The closest g object in both triples, identified without the curves.
        _, i, j = min((sep(x,target[:2]), i, j) for i,x in enumerate(g,1)
                      for j,y in enumerate(r,1) if sep(y,(float(x['ra']),float(x['dec']))) < .3)
        ig, ir = g[i-1]['oid'], r[j-1]['oid']
        def values(row, index, oid):
            ref = obs[oid,row['expid']]
            shift = sum(Dec(row['c'+str(k)]) for k in range(1,4) if k != index)/2
            return Dec(row['raw'])-shift, Dec(ref['mag'])-shift, ref['magerr']
        gd, rd = ({int(d['day']):d for d in days if d['name']==name and
                   d['band']==band and d['mag']} for band in 'gr')
        for day in sorted(gd.keys() & rd.keys()):
            x, y = gd[day], rd[day]
            gm, gc, ge = values(x,i,ig)
            rm, rc, re = values(y,j,ir)
            dt = 1440*abs(Dec(x['mjd'])-Dec(y['mjd']))
            yield dict(name=name,day=day,dt_min=dt,g=x['mag'],r=y['mag'],
                       ge=x['err'],re=y['err'],match_g=gm,match_r=rm,
                       ref_g=gc,ref_r=rc,ref_ge=ge,ref_re=re,
                       oid_g=ig,oid_r=ir,exp_g=x['expid'],exp_r=y['expid'])


def log_certificate():
    # ln 10 = 3 ln 2 + ln(5/4). Truncate the positive series for atanh.
    def ln(q):
        z = Q(1,q)
        lo = sum(2*z**i/i for i in range(1,81,2))
        return lo, lo+2*z**81/(81*(1-z*z))
    a,b = ln(3)
    c,d = ln(9)
    assert LOG < B*(3*a+c) < B*(3*b+d) < LOG+1
    assert 2*8**91*B < factorial(91)


def flux(m):
    # Fixed-point enclosure of 10^(0.4(20-m)). A shift keeps the exponent
    # positive so that interval Horner evaluation only needs positive values.
    p,q = (1+Dec('.4')*(20-m)).as_integer_ratio()
    lo, hi = p*LOG//q, (p*(LOG+1)+q-1)//q
    assert 0 <= lo <= hi <= 8*B
    l = u = B
    for i in range(90,0,-1):
        den = i*B
        l, u = B+lo*l//den, B+(hi*u+den-1)//den
    return l*SCALE//(10*B), ((u+1)*SCALE+10*B-1)//(10*B)


def boxes(row, series, k, sys):
    g,r,ge,re = [Dec(row[key]) for key in SERIES[series]]
    x1,x2 = flux(g+k*ge+sys), flux(g-k*ge-sys)
    y1,y2 = flux(r+k*re+sys), flux(r-k*re-sys)
    return ((x1[0],x2[1],y1[0],y2[1]), (x1[1],x2[0],y1[1],y2[0]))


def lower_anchor(rect, peak):
    # At fixed slope translate the intercept down until a lower edge binds.
    # For anchor i, each j contributes at most one closed slope interval.
    best, solution = 0, None
    for _,x,y,_ in rect:
        events = []
        active = 0
        for xl,xh,yl,yh in rect:
            lo, hi = 0, None
            for c,d in ((xh-x,yl-y),(x-xl,y-yh)):   # c * a >= d
                if c > 0:
                    if d > 0:
                        lo = max(lo,Q(d,c))
                elif c < 0:
                    if d >= 0:
                        break
                    hi = Q(d,c) if hi is None else min(hi,Q(d,c))
                elif d > 0:
                    break
            else:
                if hi is None or lo <= hi:
                    if lo:
                        events.append((lo,-1))
                    else:
                        active += 1
                    if hi is not None:
                        events.append((hi,1))
        if active + sum(s < 0 for _,s in events) <= best:
            continue
        events.sort()
        if active > best:
            a = events[0][0]/2 if events else Q(1)
            best, solution = active, (a,y-a*x)
        for a,s in events:
            active -= s  # starts before ends, including a singleton
            if active > best:
                best, solution = active, (a,y-a*x)
        if best == peak:
            break
    return best, solution


def covered(rect, a, b):
    return [i for i,(xl,xh,yl,yh) in enumerate(rect)
            if yl-a*xh <= b <= yh-a*xl]


def inside(sub):
    # Pairwise lower/upper comparisons give the slope range for a fixed set.
    lo, hi = Q(0), None
    for _,x,y,_ in sub:
        for u,_,_,v in sub:
            if x > u and y > v:
                lo = max(lo,Q(y-v,x-u))
            elif x < u:
                if y >= v:
                    return None
                hi = Q(y-v,x-u) if hi is None else min(hi,Q(y-v,x-u))
            elif x == u and y > v:
                return None
        if hi is not None and hi < lo:
            return None
    a = lo+1 if hi is None else (hi+lo)/2
    bottom = max(y-a*x for _,x,y,_ in sub)
    top = min(v-a*u for u,_,_,v in sub)
    assert 0 < a and bottom <= top
    return a, (bottom+top)/2


def solve(rectangles):
    outer,inner = zip(*rectangles)
    n = len(outer)
    line = inside(inner)
    if line:
        return n,line,[]
    best, candidate = lower_anchor(outer,n)
    hits = covered(outer,*candidate)
    assert len(hits) == best
    line = inside([inner[i] for i in hits])
    if line is None:
        lower,line = lower_anchor(inner,best)
        assert lower == best, 'Increase precision before claiming exact counts'
    hits = set(covered(inner,*line))
    assert len(hits) == best
    return best,line,[j for j in range(n) if j not in hits]


def summary(rows):
    for name in TARGETS:
        for series in SERIES:
            for k in (1,2):
                for sys in (Dec(0),Dec('.05')):
                    items = [(r,boxes(r,series,k,sys)) for r in rows if r['name']==name]
                    for minutes in (0,60,30):
                        part = [(r,b) for r,b in items if not minutes or r['dt_min'] <= minutes]
                        best,(a,v),miss = solve([b for _,b in part])
                        b = v/SCALE
                        yield dict(name=name,series=series,minutes=minutes,k=k,sys=sys,
                                   n=len(part),covered=best,drop=len(miss),a=float(a),
                                   b=float(b),a_exact=str(a),b_exact=str(b),
                                   excluded='|'.join(str(part[i][0]['day']) for i in miss))


def save(suffix,rows):
    with (DATA/('night-colour'+suffix+'.csv')).open('w',newline='',encoding='utf-8') as f:
        out = csv.DictWriter(f,fieldnames=rows[0],lineterminator='\n')
        out.writeheader()
        out.writerows(rows)


if __name__ == '__main__':
    log_certificate()
    with localcontext() as ctx:
        ctx.prec = 64
        rows = list(pairs())
        result = list(summary(rows))
    save('-pairs',rows)
    save('',result)
    print(len(rows),'night pairs,',len(result),'certified optima')
