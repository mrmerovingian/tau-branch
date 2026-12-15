"""3C 273. Swift/BAT transient monitor results provided by the Swift/BAT team.
Krimm et al. 2013, ApJS 209 14. Optionally pass a frozen daily ASCII export.
https://swift.gsfc.nasa.gov/results/transients/weak/3C273.lc.txt
"""
import csv
import hashlib
import sys
from collections import defaultdict
from math import fsum, sqrt
from pathlib import Path
from statistics import correlation, median

DATA = Path(__file__).resolve().parents[1]/'data'
DIGEST = 'c59bf198dab1db19748e4f37f8380cb8e558a3534c3b96c4f4dcf481434a994b'


def write(name, fields, rows):
    with (DATA/(name+'.csv')).open('w',newline='') as stream:
        file = csv.writer(stream, lineterminator='\n')
        file.writerow(fields.split())
        file.writerows(rows)


def extract(path):
    raw = path.read_bytes()
    if hashlib.sha256(raw).hexdigest()!=DIGEST:
        raise ValueError('This is a different BAT release. Recheck flags and results first.')
    rows = (s.split() for s in raw.decode('ascii').splitlines() if s and not s.startswith('#'))
    write('bat-daily','mjd rate error flag',((r[0],r[1],r[2],r[7]) for r in rows))


def read(name):
    with (DATA/(name+'.csv')).open() as file:
        return list(csv.DictReader(file))


def estimate(records):
    w = [1/e**2 for _,e in records]
    return (fsum(wi*x for wi,(x,_) in zip(w, records))/fsum(w),1/sqrt(fsum(w)))


def bins(daily, optical, width, offset):
    b, o = defaultdict(list), defaultdict(list)
    def left(mjd):
        return offset+int((float(mjd)-offset)//width)*width
    for r in daily:
        b[left(r['mjd'])].append((float(r['rate']),float(r['error'])))
    for r in optical:
        o[left(r['mjd']),r['band']].append(-float(r['mag']))
    for day in sorted(b):
        mean, err = estimate(b[day])
        def flux(band):
            x = o[day,band]
            return median(x) if len(x)>=3 else None
        yield (day,day+width,len(b[day]),mean,err,flux('g'),flux('r'))


def main():
    if len(sys.argv)>1:
        extract(Path(sys.argv[1]))
    table = read('bat-daily')
    daily = [r for r in table if r['flag']=='0']
    assert len(table)==6572 and len(daily)==6385
    assert len(set(r['mjd'] for r in table))==len(table)
    optical = read('dense-observed')
    results = []
    for width in (15,30,60):
        for offset in range(width):
            rows = list(bins(daily,optical,width,offset))
            if width==30 and offset==0:
                write('bat-month','start stop n rate error neg_mag_g neg_mag_r',rows)
            for i, band in enumerate('gr',5):
                pairs = [(r[3], r[i]) for r in rows if r[2]>=width/2 and r[i] is not None]
                x,y = zip(*pairs)
                results.append((width,offset,band,len(x),correlation(x,y)))
        for band in 'gr':
            a = [r for r in results if r[0]==width and r[2]==band]
            print(a[0], 'range',min(r[-1] for r in a),max(r[-1] for r in a))
    write('bat-offsets','width offset band n pearson',results)


if __name__=='__main__':
    main()
