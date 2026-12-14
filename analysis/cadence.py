"""3C 273, NEOWISE. Finite schedule of a two-band reverberation experiment."""
from bisect import bisect_left, bisect_right
from decimal import Decimal
from pathlib import Path
from math import erf, log, sqrt
from statistics import NormalDist, median
import csv

ROOT = Path(__file__).resolve().parents[1]
DAY = 10**8  # exact ticks at the precision of the MJD column
DILATION = 115800000  # illustrative redshift z=0.158
SELECTIONS = (0,5,3)


def load(cut):
    with (ROOT/'data/quasar-observed.csv').open() as f:
        return [r for r in csv.DictReader(f)
                if not cut or max(float(r[k]) for k in ('w1rchi2','w2rchi2')) < cut]


def stamp(row):
    return int(Decimal(row['mjd'])*DAY)


def groups(rows):
    out = []
    for row in sorted(rows,key=stamp):
        if not out or stamp(row)-stamp(out[-1][-1])>10*DAY:
            out.append([])
        out[-1].append(row)
    return out


def offsets(times,j,X):
    return sorted(t-(lag+24*i)*DILATION for lag in ((4,25) if X else (13,16))
                  for i in range(j+1) for t in times)


def coverage(times,j):
    x,y = offsets(times,j,True),offsets(times,j,False)
    distance, overlap = 10**20,0
    for u in x:
        p = bisect_left(y,u)
        distance = min(distance,*(abs(u-v) for v in y[max(0,p-1):p+1]))
        overlap += bisect_left(y,u+DAY)-bisect_right(y,u-DAY)
    return distance/DAY, overlap


def photometry(rows):
    color = [(float(r['w1_mag'])-float(r['w2_mag']),
              float(r['w1_err'])+float(r['w2_err'])) for r in rows]
    z = max((a-b)/(u+v) for a,u in color for b,v in color)
    threshold = NormalDist().inv_cdf(1-.05/(4*len(rows)))
    return z,threshold


def bound(rows,j,sigma=None):
    # Max over paired signals sharing every prefix term, tails positive and bounded.
    square = sum(((2.5/log(10))*gain*.1**(j+1)/.9/(sigma or float(r[field])))**2
                 for r in rows for gain,field in ((.2375,'w1_err'),(.23,'w2_err')))
    return .5+.5*erf(sqrt(square/8))


def analyse(cut):
    rows = load(cut)
    times = sorted(stamp(r) for r in rows)
    gaps = {b-a for i,a in enumerate(times) for b in times[i+1:]}
    short = max(d for d in gaps if d<=10*DAY)/DAY
    long = min(d for d in gaps if d>10*DAY)/DAY
    z,crit = photometry(rows)
    for j in range(9):
        minimum,pairs = coverage(times,j)
        yield dict(cut=cut,n=len(rows),visits=len(groups(rows)),short=short,long=long,
                   j=j,distance=minimum,overlaps=pairs,color_z=z,threshold=crit,
                   upper=bound(rows,j) if not pairs else None,
                   floor_upper=bound(rows,j,.005) if not pairs else None)


def visits(cut):
    for i,group in enumerate(groups(load(cut))):
        def med(key):
            return median(float(r[key]) for r in group)
        yield dict(cut=cut,visit=i+1,n=len(group),mjd=med('mjd'),
                   W1=med('w1_mag'),W2=med('w2_mag'))


def export(name,source):
    rows = [r for cut in SELECTIONS for r in source(cut)]
    with (ROOT/'data'/(name+'.csv')).open('w',newline='') as f:
        w = csv.DictWriter(f,fieldnames=rows[0],lineterminator='\n')
        w.writeheader()
        w.writerows(rows)
    return rows


if __name__=='__main__':
    export('visits',visits)
    for r in export('cadence',analyse):
        if r['j'] in (5,6):
            print(r)
