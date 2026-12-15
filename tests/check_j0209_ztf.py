"""Check the local J0209 IRSA subset, photometric conversion, gaps and two time windows."""
import csv
from collections import Counter
from hashlib import sha256
from math import acos, cos, degrees, exp, isclose, log, radians, sin
from pathlib import Path
from statistics import median

DATA = Path(__file__).resolve().parents[1]/'data'
EXPECTED = {'400113200005667':('g','400',171),'400213200002707':('r','400',334),
            '1445107100004182':('g','1445',26),'1445207100000354':('r','1445',47)}


def check(x,y):
    assert isclose(float(x),float(y),rel_tol=1e-10,abs_tol=1e-10),(x,y)


def flux(m):
    return 3631*exp(log(10)*(3-.4*m))


def days(records,k=0):
    dates = sorted(set(int(float(r['start'])+15/86400) for r in records))
    values = [median(flux(float(r['mag'])-k*float(r['magerr'])) for r in records
                     if d<=float(r['mjd'])<d+1) for d in dates]
    return len(dates),median(values)


def main():
    path = DATA/'j0209-ztf.csv'
    with path.open() as f:
        rows = list(csv.DictReader(f))
    assert sha256(path.read_bytes()).hexdigest()=='4e3189b4d7db9b315a850815f29cb01e3ee591ac74a7403b34176c41945b36df'
    assert len(rows)==len({r['expid'] for r in rows})==578
    assert Counter(r['oid'] for r in rows)=={o:v[2] for o,v in EXPECTED.items()}
    times = [float(r['mjd']) for r in rows]
    assert times==sorted(times)
    for r in rows:
        oid = r['oid']
        assert (r['band'],r['field'])==EXPECTED[oid][:2]
        assert int(r['catflags'])==0 and float(r['exptime'])==30
        assert 0<float(r['chi'])<=2 and abs(float(r['sharp']))<=1 and 0<float(r['magzprms'])<=.1
        a,b,c = map(radians,(float(r['dec']),.78862,float(r['ra'])-32.30011))
        dot = sin(a)*sin(b)+cos(a)*cos(b)*cos(c)
        assert degrees(acos(min(1,dot)))*3600<=1
        assert abs((float(r['mjd'])-float(r['start']))*86400-15)<1e-6
        m = float(r['mag'])
        check(r['flux'],flux(m))
        assert float(r['magerr'])>0
        h = 1.e-5
        assert isclose(float(r['err']),(flux(m-h)-flux(m+h))/(2*h)*float(r['magerr']),rel_tol=1e-8)
    with (DATA/'echo-optical.csv').open() as f:
        end = max(float(r['mjd']) for r in csv.DictReader(f) if r['id']=='1716222')
    assert end==58429.227584
    for band,expected in [('g',[(35,27,.01607537855892),(36,29,.01917717930625),(126,117,.01709537252393)]),
                          ('r',[(59,41,.03717958765921),(66,49,.04178555432126),(256,218,.03980160538941)])]:
        a,b,c = [[r for r in rows if r['band']==band and l<float(r['mjd'])<=h]
                 for l,h in ((0,end),(end,58847),(58847,1e5))]
        for subset,(n,d,med) in zip((a,b,c),expected):
            count,v = days(subset)
            assert len(subset)==n and count==d
            check(v,med)
        t = [float(r['mjd']) for r in b]
        check(max(u-v for v,u in zip(t,t[1:])),171.2591551 if band=='g' else 134.3709723)
        assert days(b,-1)[1]<days(a,1)[1] and days(b,1)[1]>days(a,-1)[1]
        for predicate in [lambda r:r['field']=='400',
                          lambda r:float(r['limitmag'])>=(21.2 if band=='g' else 20.7)]:
            assert days(list(filter(predicate,b)))[1]>days(list(filter(predicate,a)))[1]
    print('578 J0209 ZTF detections, 4 objects, 2 filters, 3 windows and depth checks OK')


if __name__=='__main__':
    main()
