"""Independent four-source certificates for the 29 April 2018 colour test."""
import csv
import sys
from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path
from statistics import median

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/'analysis'))
sys.dont_write_bytecode = True
import rapid_colour


def rows(name):
    with (ROOT/'data'/name).open() as f:
        return list(csv.DictReader(f))


def certify(delta, xy):
    def area(i,j,k):
        x,y = xy[i]
        a,b = xy[j]
        u,v = xy[k]
        return (a-x)*(v-y)-(b-y)*(u-x)

    best = F(-1)
    for ids in combinations(delta,4):
        w = [(-1)**j*area(*(ids[:j]+ids[j+1:])) for j in range(4)]
        s = sum(x*delta[i] for x,i in zip(w,ids))
        bound = abs(s)/(2*sum(map(abs,w)))
        if bound>best:
            best, active, signs = bound, ids, [1 if x*s>0 else -1 for x in w]
    # Exact upper certificate: a plane through three adjusted differences.
    a,b,c,_ = active
    A,B,C,_ = [delta[i]-2*best*j for i,j in zip(active,signs)]
    for k,d in delta.items():
        pred = (A*area(k,b,c)+B*area(a,k,c)+C*area(a,b,k))/area(a,b,c)
        assert abs(pred-d)<=2*best
    return best,active


def check():
    obs = rows('dense-observed.csv')
    meta = {r['expid']:r for r in obs}
    meas = {(r['expid'],r['oid']):r for r in obs+rows('rapid-controls.csv')}
    rec = rows('rapid-colour.csv')
    assert rec==list(rapid_colour.observations(None,False)) and len(rec)==903
    by = defaultdict(dict)
    for v in rec:
        g = v['g_oid']
        d = int(v['mjd'])
        assert d!=58237 and d not in by[g]
        for b in 'gr':
            e,k = v[b+'_expid'],v[b+'_oid']
            assert meta[e]['band']==b and int(F(meta[e]['mjd']))==d
            assert meta[e]['clrcoeff']==v['c'+b]
            if k!='473201200005886':
                assert meas[e,k]['mag']==v[b]
        y = F(v['colour'])
        assert F(v['g'])+F(v['cg'])*y-F(v['r'])-F(v['cr'])*y==y
        by[g][d] = y
    quasar = '473101200004287'
    assert len(by)==12 and len(by[quasar])==237
    e,f = '48316910','48325116'
    dc = F(meta[f]['clrcoeff'])-F(meta[e]['clrcoeff'])
    assert dc==F('0.0516418963')
    xy = {i:tuple(F(meas[e,i][k]) for k in ('ra','dec')) for i in by}
    raw = {i:F(meas[f,i]['mag'])-F(meas[e,i]['mag']) for i in by}
    fit = rapid_colour.estimates(rec)
    for (sample,mode),expected in fit.items():
        delta = {}
        for i,dates in by.items():
            if sample=='controls' and i==quasar:
                continue
            c = 0 if mode=='none' else median(z for d,z in dates.items()
                                              if mode=='all_dates' or abs(d-58237)<=30)
            delta[i] = raw[i]+dc*c
        result,active = certify(delta,xy)
        assert result==expected
        assert '473101200004566' not in active
        print(sample,mode,active)
    print('OK: 903 daily colour pairs, six exact dual and primal certificates.')


if __name__=='__main__':
    check()
