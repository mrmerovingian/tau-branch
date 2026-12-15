"""Check J1028+2351 visit 9/21 robustness by enumerating substitutions."""
import csv
from fractions import Fraction as F
from pathlib import Path
from statistics import median

DATA = Path(__file__).resolve().parents[1]/'data'
BIG = F(1000)


def rows(name):
    with (DATA/(name+'.csv')).open(encoding='utf-8') as f:
        return [r for r in csv.DictReader(f) if r.get('name','J1028+2351')=='J1028+2351']


def eq(actual, expected):
    assert abs(F(actual)-expected)<F(1,10**10), (actual,expected)


def controls(c,scheme):
    if scheme=='raw':
        return [0]
    if scheme=='free':
        return [median([c[0]+F(1,10),c[1]+F(205822,10**7),c[2]])]
    options=[median(c)]
    for k in range(len(c)):
        rest=c[:k]+c[k+1:]
        if scheme=='omit':
            options.append(median(rest))
        if scheme=='replace':
            options.extend([median(rest+[s]) for s in [-BIG,BIG]])
    return options


def g_endpoint(snapshot, scheme, sign):
    result=[]
    for point in snapshot:
        if point['raw']:
            c=[F(point[f'c{i}']) for i in (1,2,3)]
            m=F(point['raw'])
            result.append((max(sign*(m-z) for z in controls(c,scheme)),F(point['err'])))
        else:
            result.append((BIG,0))
    return result


def gap(a,b,scale,bad):
    # All eligible target substitutions are tried individually, in either window.
    x,y=([v+scale*e for v,e in p] for p in (a,b))
    medians=[median(x)+median(y)]
    if bad:
        for original, other in [(x,y),(y,x)]:
            medians.extend(median(original[:i]+[BIG]+original[i+1:])+median(other)
                           for i in range(len(original)))
    return -max(medians)


def shift(windows):
    diffs=[]
    for j in (1,2,3):
        def delta(r):
            terms=[F(r[f'c{k}']) for k in (1,2,3) if k!=j]
            return F(r[f'c{j}'])-sum(terms)/2
        a,b=(median(delta(r) for r in x) for x in windows)
        diffs.append(abs(a-b))
    return max(diffs)


def accepted(raw):
    return [r for r in raw if r['qual_frame']=='10' and F(r['qi_fact'])==1
           and F(r['saa_sep'])>=5 and r['moon_masked']=='00' and r['cc_flags']=='0000'
           and r['satnum']=='0000' and r['nb']=='1' and set(r['ph_qual'])<=set('ABC')
           and all(F(r['w'+s+'sat'])==0 and 0<F(r['w'+s+'sigmpro'])<=F(3,10)
                   for s in '12')]


def infrared(valid,centers,band,scheme):
    col=band.lower()+'mpro'
    baseline={str(i):median(F(r[col]) for r in valid if int(r['idx'])==i) for i in range(1,6)}
    stats=[]
    for center,sign in zip(centers,(-1,1)):
        frames={}
        for r in valid:
            if abs(F(r['mjd'])-center)<10:
                frames.setdefault(F(r['mjd']),{})[r['idx']]=F(r[col])
        scores=[]
        shifts={i:[] for i in baseline}
        for frame in frames.values():
            active=baseline.keys() & frame.keys()
            if len(active)<3:
                continue
            residual={k:frame[k]-baseline[k] for k in active}
            for k in residual:
                shifts[k].append(residual[k]-median(residual[q] for q in active if q!=k))
            if '0' in frame:
                choices=controls(list(residual.values()),'omit' if scheme=='fixed' else scheme)
                scores.append(max(sign*(frame['0']-d) for d in choices))
            else:
                scores.append(BIG)
        assert len(scores)==(11 if sign<0 else 8)
        stats.append((-median(scores),{k:median(v) for k,v in shifts.items() if len(v)>=3}))
    a,b=stats
    return a[0]+b[0],max(abs(a[1][k]-b[1][k]) for k in a[1].keys() & b[1].keys())


def graph(width,record,remove=False):
    nodes={}
    for r in rows('ordering-samples'):
        if int(r['k'])==0 and int(r['width'])==width:
            v,b=int(r['visit']),r['band']
            if remove and v==9 and b=='g':
                continue
            nodes.setdefault(v,{})[b]=(F(r['lo']),F(r['hi']))
    expected=F(record['no_g9' if remove else 'network'])
    if not remove:
        parent,=[r for r in rows('ordering') if int(r['width'])==width
                 and int(r['k'])==0 and r['mode']=='all']
        eq(parent['e'],expected)
    for direction in (1,-1):
        bound=expected+direction*F(1,10**10)
        incoming={i:set() for i in nodes}
        for i,a in nodes.items():
            for j,b in nodes.items():
                if any(b[k][0]-a[k][1]>2*bound for k in a.keys() & b.keys()):
                    incoming[j].add(i)
        while incoming:
            front={j for j,p in incoming.items() if not p}
            if not front:
                break
            incoming={j:p-front for j,p in incoming.items() if j not in front}
        assert bool(incoming)==(direction<0)


def main():
    reports={(int(r['width']),r['scheme'],int(r['bad'])):r for r in rows('order-control')}
    assert len(reports)==24
    centers=[F(r['mjd']) for r in rows('infrared') if int(r['visit']) in (9,21)]
    optical=rows('epochs-days')
    valid=accepted(rows('infrared-observed'))
    for center, expected in zip(centers, ('0.067144471106','3.06759137111')):
        moments=[F(r['mjd']) for r in optical if r['band']=='g' and r['mag']
                 and abs(F(r['mjd'])-center)<=20]
        eligible={}
        for r in valid:
            if abs(F(r['mjd'])-center)<10:
                eligible.setdefault(F(r['mjd']),set()).add(r['idx'])
        ir_times=[t for t,s in eligible.items() if '0' in s and len(s)>=4]
        assert len(ir_times)==(9 if center==centers[0] else 8)
        eq(min(abs(t-u) for t in ir_times for u in moments),F(expected))
    ir={(b,s):infrared(valid,centers,b,s) for b in ('w1','w2')
        for s in ('raw','fixed','omit','replace')}
    for h in (20,35,60):
        windows=[[r for r in optical if r['band']=='g' and abs(F(r['mjd'])-c)<=h] for c in centers]
        if h==20:
            assert [(sum(bool(r['mag']) for r in w),len(w)) for w in windows]==[(3,3),(9,11)]
        for s in ('raw','fixed','omit','replace'):
            a,b=g_endpoint(windows[0],s,1),g_endpoint(windows[1],s,-1)
            for bad in (0,1):
                row=reports[h,s,bad]
                d=gap(a,b,0,bad)
                eq(row['g'],d)
                eq(row['err_g'],gap(a,b,1,bad))
                eq(row['field_g'],shift(windows))
                for band in ('w1','w2'):
                    lo,calibration=ir[band,s]
                    eq(row[band],lo)
                    eq(row['field_'+band],calibration)
                eq(row['pair'],min(d,max(ir[band,s][0] for band in ('w1','w2')))/2)
                t=F(row['multiplier'])
                for factor in (-1,1):
                    assert factor*gap(a,b,t+factor*F(1,10**10),bad)<0
                for remove in (False,True):
                    graph(h,row,remove)
                if h==20 and s=='replace':
                    aa=g_endpoint(windows[0],'free',1)
                    bb=g_endpoint(windows[1],'free',-1)
                    eq(row['g'],gap(aa,bb,0,bad))
    print('24 pair scenarios, exact rank bounds, field drifts and graph thresholds checked.')


if __name__=='__main__':
    main()
