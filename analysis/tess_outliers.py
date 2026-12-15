"""Sky Patrol jumps and local pixel diagnostics for consecutive TESS FFIs."""
import csv
import gzip
import math
import struct
from pathlib import Path
from statistics import median

DATA = Path(__file__).resolve().parents[1]/'data'


def read(name,n):
    with (DATA/(name+'.csv')).open() as f:
        return [r for r in csv.DictReader(f) if int(r['sector'])==n]


def records(n):
    obs = read('tess',n)
    stamps = read('tess-pixels',n)
    with gzip.open(DATA/f'tess-pixels-{n}.f32.gz','rb') as f:
        images = list(struct.iter_unpack('<242f',f.read()))
    assert len(obs)==len(images)==len(stamps)
    x,y = (float(stamps[0][k]) for k in ('x','y'))
    cx,cy = round(x),round(y)
    far = [j for j in range(121) if (j%11-x)**2+(j//11-y)**2>=16]
    core = [j for j in range(121) if abs(j%11-cx)<=1 and abs(j//11-cy)<=1]
    bg,centres = [],[]
    for i,v in enumerate(images):
        assert int(stamps[i]['i'])==i and stamps[i]['image_id']==obs[i]['image_id']
        b = median(v[j] for j in far)
        bg.append(b)
        power = sum(v[j]-b for j in core)
        assert power>0
        centres.append((sum((v[j]-b)*(j%11) for j in core)/power,
                        sum((v[j]-b)*(j//11) for j in core)/power))
    step = {46:600,91:200}[n]
    for i,(a,b) in enumerate(zip(obs,obs[1:])):
        dt = (float(b['bjd'])-float(a['bjd']))*86400
        if abs(dt/step-1)>.05:
            continue
        dm = float(b['flux'])-float(a['flux'])
        z = dm/math.hypot(float(a['flux_err']),float(b['flux_err']))
        p,q = images[i],images[i+1]
        score = [(q[j]-p[j]-bg[i+1]+bg[i])/math.hypot(p[j+121],q[j+121]) for j in range(121)]
        j = max(range(121),key=lambda k:abs(score[k]))
        yield dict(i=i,seconds=dt,flux=dm,percent=100*dm/float(a['flux']),z=z,
                   sky=max(bg[i:i+2]),levels=bg[i:i+2],shift=math.dist(*centres[i:i+2]),
                   peak=score[j],pixel=(j%11,j//11),central=score[cy*11+cx],
                   clean=a['quality']==b['quality']=='0')


def top(rows,key,factor):
    # A fixed fraction of the sample rounded up. Ties keep the first row.
    ranked = sorted(rows,key=lambda r:-abs(r[key]))[:math.ceil(len(rows)/factor)]
    return {r['i'] for r in ranked}


def main():
    all_rows = []
    for n in (46,91):
        rows = list(records(n))
        all_rows.extend(rows)
        print('Sector',n)
        for key in ('flux','z','peak'):
            print('Largest |'+key+'|:',max(rows,key=lambda r:abs(r[key])))
        for sample in (rows,[r for r in rows if r['clean']]):
            high = top(sample,'sky',10)
            moved = top(sample,'shift',10)
            raw = top(sample,'flux',100)
            scaled = top(sample,'z',100)
            print('n, top 1%, overlaps with high sky / large shifts (raw, scaled):',
                  len(sample),len(raw),len(raw&high),len(raw&moved),len(scaled&high),len(scaled&moved))
        high = top(rows,'sky',10)
        for inside in (True,False):
            group = [r for r in rows if (r['i'] in high)==inside]
            print('Sky decile' if inside else 'Remaining','median |dF| and |z|:',
                  median(abs(r['flux']) for r in group),median(abs(r['z']) for r in group))
    assert len(all_rows)==10072
    threshold = max(abs(r['z']) for r in all_rows)
    print('|z|>3:',sum(abs(r['z'])>3 for r in all_rows),'of',len(all_rows))
    print('Gaussian benchmark, corrected for all differences:',
          min(1.,len(all_rows)*math.erfc(threshold/math.sqrt(2))))


if __name__=='__main__':
    main()
