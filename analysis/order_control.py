"""Adversarial check of visits 9 and 21 of J1028+2351. See notes/order-control.md."""
import csv
from math import inf
from pathlib import Path
from statistics import median

ROOT = Path(__file__).resolve().parents[1]/'data'
NAME = 'J1028+2351'
VISITS = (9,21)


def read(name):
    with (ROOT/(name+'.csv')).open(encoding='utf-8') as file:
        return [r for r in csv.DictReader(file) if r['name']==NAME]


def g_frames(days, center, width):
    return [(None if not r['mag'] else float(r['raw']),
             None if not r['mag'] else float(r['err']),
             {j:float(r['c'+str(j)]) for j in (1,2,3)})
            for r in days if r['band']=='g' and abs(float(r['mjd'])-center)<=width]


def clean(r):
    return (r['cc_flags']==r['satnum']=='0000' and r['moon_masked']=='00'
            and int(r['qual_frame'])==10 and float(r['qi_fact'])==1 and r['nb']=='1'
            and float(r['saa_sep'])>=5 and all(c in 'ABC' for c in r['ph_qual'][:2])
            and all(0<float(r['w'+i+'sigmpro'])<=.3 and float(r['w'+i+'sat'])==0
                    for i in '12'))


def wise_frames(raw, band, centers):
    valid = {j:{} for j in range(6)}
    for row in raw:
        if clean(row):
            valid[int(row['idx'])][row['scan_id'],row['frame_num']] = row
    base = {j:median(float(r[band+'mpro']) for r in series.values())
            for j,series in valid.items() if j}
    frames = [{},{}]
    for j in base:
        for f,r in valid[j].items():
            for k,center in enumerate(centers):
                if abs(float(r['mjd'])-center)<10:
                    frames[k].setdefault(f,{})[j] = float(r[band+'mpro'])-base[j]
    result = []
    for visit in frames:
        rows = []
        for f,c in visit.items():
            if len(c)>=3:
                target = valid[0].get(f)
                rows.append((float(target[band+'mpro']) if target else None,
                             float(target[band+'sigmpro']) if target else None,c))
        result.append(rows)
    return result


def drift(pair):
    values=[]
    for window in pair:
        checks={}
        for _,_,field in window:
            for j,x in field.items():
                others=[z for k,z in field.items() if k!=j]
                checks.setdefault(j,[]).append(x-median(others))
        values.append({j:median(v) for j,v in checks.items() if len(v)>=3})
    a,b=values
    return max(abs(b[k]-a[k]) for k in (a.keys() & b.keys()))


def top(frames, sign, scheme, bad, scale):
    # Maximise the median of sign*(target - common correction), allowing
    # unknown target values and then replacing the smallest remaining values.
    points=[]
    for value,error,field in frames:
        if value is None:
            points.append(inf)
            continue
        c=sorted(sign*v for v in field.values())
        if scheme=='replace':
            c=[-inf]+c[:-1]
        elif scheme=='omit':
            c=c[:-1]
        correction=0 if scheme=='raw' else median(c)
        points.append(sign*value-correction+scale*error)
    return median(sorted(points)[bad:]+[inf]*bad)


def lower(pair, scheme, bad=0, scale=0.):
    return min(-top(pair[0],1,scheme,i,scale)-top(pair[1],-1,scheme,bad-i,scale)
               for i in range(bad+1))


def threshold(pair, scheme, bad):
    lo,hi=0.,10.
    assert lower(pair,scheme,bad,lo)>0 and lower(pair,scheme,bad,hi)<0
    for _ in range(50):
        mid=(lo+hi)/2
        if lower(pair,scheme,bad,mid)>0:
            lo=mid
        else:
            hi=mid
    return hi


def network_cost(samples, width, remove=False):
    # Independently maximise the minimum strict separation around a cycle.
    v={}
    for r in samples:
        key=int(r['visit'])
        if int(r['k'])==0 and int(r['width'])==width and not (remove and key==9 and r['band']=='g'):
            v.setdefault(key,{})[r['band']]=(float(r['lo']),float(r['hi']))
    d={(i,j):max([0.]+[(v[j][b][0]-v[i][b][1])/2 for b in v[i].keys() & v[j].keys()])
       for i in v for j in v}
    for k in v:
        for i in v:
            for j in v:
                d[i,j]=max(d[i,j],min(d[i,k],d[k,j]))
    return max(d[i,i] for i in v)


def compute():
    days=read('epochs-days')
    sources=read('infrared')
    centers=[float(r['mjd']) for r in sources if int(r['visit']) in VISITS]
    raw=read('infrared-observed')
    w1,w2=[wise_frames(raw,b,centers)[::-1] for b in ('w1','w2')]
    samples=read('ordering-samples')
    rows=[]
    for width in (20,35,60):
        g=[g_frames(days,c,width) for c in centers]
        full=network_cost(samples,width)
        without=network_cost(samples,width,True)
        for scheme in ('raw','fixed','omit','replace'):
            for bad in (0,1):
                # The parent test already lets WISE omit one neighbour per
                # frame. Keep that convention for the fixed optical controls.
                wise='omit' if scheme=='fixed' else scheme
                dg=lower(g,scheme,bad)
                d1,d2=lower(w1,wise),lower(w2,wise)
                e=max(0.,min(dg,max(d1,d2))/2)
                rows.append(dict(width=width,scheme=scheme,bad=bad,g=dg,w1=d1,w2=d2,
                                 pair=e,err_g=lower(g,scheme,bad,1.),
                                 multiplier=threshold(g,scheme,bad),field_g=drift(g),
                                 field_w1=drift(w1),field_w2=drift(w2),
                                 network=full,no_g9=without))
    return rows


if __name__=='__main__':
    table=compute()
    with (ROOT/'order-control.csv').open('w',encoding='utf-8',newline='') as file:
        writer=csv.DictWriter(file,table[0].keys(),lineterminator='\n')
        writer.writeheader()
        writer.writerows(table)
    for r in table:
        print(r['width'],r['scheme'],r['bad'],
              *(round(r[k],6) for k in ('g','pair','err_g','multiplier')))
