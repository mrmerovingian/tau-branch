"""Independent rational lower bounds for the colour-curvature contradictions."""
import csv
from collections import defaultdict
from functools import lru_cache
from fractions import Fraction as Q
from pathlib import Path

DATA=Path(__file__).resolve().parents[1]/'data'
UNIT=10**25
BANDS={'raw':[(5000,5500),(5500,5800),(5800,6200),(6200,6500),(6500,7000)],
       'shift':[(5000,5300),(5300,5600),(5600,6100),(6100,6500),(6500,7000)]}
A=[(6250,6340),(6840,7000)]
G=[(5000,5110),(5180,5460),(5540,5850),(5950,6220),(6740,6870)]
MASK={'raw':[], 'air':A, 'agn':G, 'both':A+G, 'hb':[G[2]], 'o2b':[A[1]]}


def read(name):
    with (DATA/(name+'.csv')).open() as f:
        return list(csv.DictReader(f))


@lru_cache(None)
def geometry(mask):
    bands=BANDS['shift' if mask.startswith('shift_') else 'raw']
    cuts=MASK[mask.split('_')[-1]]
    out=[]
    for lo,hi in bands:
        cells=[p for p in range(lo,hi) if not any(a<=p<b for a,b in cuts)]
        x,y=cells[0],cells[-1]+1
        out.append((Q(x+y,2),Q(y-x,2)))
    return out


def log_bounds(x):
    # log(x)=2 atanh((x-1)/(x+1)); for x in [1,2], tail after
    # term 49 is bounded by 2*(1/3)^51/(51*(1-1/9)).
    assert 1<=x<=2
    z=(x-1)/(x+1)
    z0=int(z*UNIT)
    z1=z0+1
    l=h=0
    p,q=z0,z1
    for j in range(1,50,2):
        l+=2*p//j
        h+=2*q//j+1
        p=p*z0*z0//UNIT**2
        q=q*z1*z1//UNIT**2+1
    assert Q(2*UNIT,3**51*51)*Q(9,8)<1
    return l,h+1


L2,H2=log_bounds(Q(2))


@lru_cache(None)
def log(x):
    assert x>0
    k=0
    while x<1:
        x*=2
        k-=1
    while x>2:
        x/=2
        k+=1
    lo,hi=log_bounds(x)
    return lo+min(k*L2,k*H2),hi+max(k*L2,k*H2)


def main():
    inputs=read('stokes-flux')
    selected={'all':{int(r['idx']) for r in inputs},
              'slit':{int(r['idx']) for r in inputs if r['aperture']=='5' and
                      int(r['cycle'])>=3 and Q(r['airmass'])<=Q('1.5')},
              'march':{int(r['idx']) for r in inputs if r['date'].startswith('2010-03')}}
    values={(r['mask'],int(r['idx'])):[Q(r['I'+str(b)]) for b in range(1,6)]
            for r in read('continuum')}
    cert=defaultdict(list)
    for r in read('tilt'):
        cert[r['mask'],r['sample'],int(r['drift']),int(r['group'])].append(r)
    assert len(cert)==379
    seen=defaultdict(set)
    for (mask,sample,drift,g),rows in cert.items():
        assert len(rows)==3 and len({r['lower'] for r in rows})==1
        idx={int(r['idx']) for r in rows}
        assert len(idx)==3 and idx<=selected[sample] and not idx&seen[mask,sample,drift]
        seen[mask,sample,drift].update(idx)
        budget=Q(rows[0]['lower'])/100
        limit=2*log((1+budget)/(1-budget))[1]
        slope=Q(log(1+Q(max(0,drift),100))[1],2000) if drift>0 else 0
        for r in rows:
            i=int(r['idx'])
            assert {int(r['first']),int(r['last'])}==idx-{i}
            a,b,c=[int(x)-1 for x in r['bands']]
            assert 0<=a<b<c<5
            (x,A1),(y,B1),(z,C1)=(geometry(mask)[v] for v in (a,b,c))
            h=(z-y)/(z-x)
            # Minimal possible curvature gap over all admissible continuous slopes.
            loss=2*slope*(h*A1+B1+(1-h)*C1)
            for j in idx-{i}:
                terms=[log(values[mask,j][bnd]/values[mask,i][bnd]) for bnd in (a,b,c)]
                margin=h*terms[0][0]+(1-h)*terms[2][0]-terms[1][1]-loss
                assert margin>limit, (mask,sample,drift,g,i,j)
    print('Checked',len(cert),'triples and',len(cert)*6,'strict directed comparisons with rational intervals.')


if __name__ == "__main__":
    main()
