"""Check convergence, causal cross-checks and signs in the published tables.
The independent evolution uses the null constraints in analysis/focus.cpp.
"""
import csv
from collections import defaultdict
from fractions import Fraction as F
from math import isfinite, sin, sqrt, tanh
from pathlib import Path

DATA=Path(__file__).resolve().parents[1]/'data'


def load(name,key):
    data=defaultdict(list)
    with (DATA/(name+'.csv')).open() as f:
        for row in csv.DictReader(f):
            row={k:(v if k=='run' else float(v)) for k,v in row.items()}
            assert all(isfinite(v) for k,v in row.items() if k!='run')
            data[row[key]].append(row)
    return data


def difference(a,b,key):
    assert len(a)==len(b)
    assert all(abs(x['time']-y['time'])<1.e-12 for x,y in zip(a,b))
    return max(abs(x[key]-y[key]) for x,y in zip(a,b))


def check_evolution():
    data=load('wall','run')
    focus=load('wall-focus','n')
    assert len(data)==10 and len(focus)==8
    for run,arr in data.items():
        assert len(arr)==(21 if run.startswith('t') else 191)
        for v in arr:
            assert abs(v['compact']-1-v['plus']*v['minus'])<1.e-11
            assert v['minY']>-.00001 and v['maxMinus']<0
            assert v['R']>0 and v['minPlus']<=v['plus']+1.e-11
            assert v['dt']*v['n']<=v['cfl']+1.e-10
    for run,nodes,x in [('g16',(4000,8000,16000,32000),-.27),
                        ('t8',(1000000,2000000,4000000,8000000),.054)]:
        main=data[run]
        sequence=('g2','g4','g8','g16') if run=='g16' else ('t1','t2','t4','t8')
        for v in ('constraint','l1'):
            errors=[max(r[v] for r in data[t]) for t in sequence]
            assert all(a>3*b for a,b in zip(errors,errors[1:])),errors
        for key in ('compact','plus','minus','ric'):
            errors=[difference(data[a],data[b],key) for a,b in zip(sequence,sequence[1:])]
            assert all(a>1.6*b for a,b in zip(errors,errors[1:])),(key,errors)
        stride=2 if run=='t8' else 1
        a=main[::stride]
        for n in nodes:
            assert len(focus[n])==len(a)
            for q in focus[n]:
                assert abs(q['compact']-1-q['plus']*q['minus'])<1.e-11
        errors=[difference(a,focus[n], 'compact') for n in nodes]
        print(run,'maximum compactness disagreement by characteristic density',errors)
        assert errors[-1]<(5.e-11 if run=='t8' else 5.e-9)
        for k in ('R','sigma','Y','plus','minus','ric'):
            assert difference(a,focus[nodes[-1]],k)<(1.e-5 if k=='ric' else 1.e-7)
        profiles=load('wall-wide' if run=='g16' else 'wall-thin','time')
        assert len(profiles)==(20 if run=='g16' else 11)
        for stamp,pts in profiles.items():
            ref=next(v for v in main if abs(v['time']-stamp)<1.e-12)
            assert len(pts)==(337 if run=='g16' else 251)
            for pt in pts:
                assert abs(pt['compact']-1-pt['plus']*pt['minus'])<2.e-11
                assert pt['compact']<=ref['maxCompact']+1.e-10
            probe=next(pt for pt in pts if abs(pt['x']-x)<1.e-12)
            assert all(abs(probe[k]-ref[k])<1.e-10 for k in probe if k!='x')
    for key in ('g2','g4','g8','g16','buffer','vac'):
        a=data[key]
        assert a[0]['maxCompact']<.967
        assert a[172]['minPlus']>0 and a[173]['minPlus']<0
        assert a[175]['plus']>0 and a[176]['plus']<0
        assert a[180]['compact']>1.0024 and a[180]['plus']<-.011 and a[180]['minus']<-.22
    assert difference(data['g8'],data['buffer'],'compact')<3.e-8
    assert difference(data['g8'],data['vac'],'compact')>1.e-6
    assert max(q['constraint'] for q in data['g16'])<.00008
    assert max(q['reduction'] for q in data['g16'])<.000001
    assert max(q['constraint'] for q in data['t8'])<5.e-8
    assert max(q['reduction'] for q in data['t8'])<3.e-8
    assert min(q['minPlus'] for q in data['t8'])>.25
    assert data['t8'][0]['ric']>5 and data['t8'][-1]['ric']<-2.8


def check_width():
    # Uniform existence of an interior critical point by continuous dependence.
    assert F('.219')**2<F('.048')
    assert 1-F('.93')**2/F('1.01')<F('.38')**2
    assert F('1.01')/F('.86')+F('.04')<F('1.22')
    assert F('1.22')/2*(3*F('.04')+F('.09')**2/F('.04'))<F('.219')
    assert F('.38')+F('.09')**2/(4*F('.93'))-F('.93')/2<0
    # Independent midpoint integration with the initial gamma from parent-layer.
    with (DATA/'parent-layer.csv').open() as f:
        start=next(r for r in csv.DictReader(f) if float(r['ratio'])==1.01)
    def gate(t):
        return .5+.5*tanh((t-.5)/(t*(1-t))) if 0<t<1 else float(t>=1)
    scan=load('wall-width','delta')
    for d in (.0001,.09):
        q=scan[d]
        assert len(q)==81 and abs(q[40]['minimum'])<1.e-7
        assert all(v['minimum']<0 for v in q[:40])
        assert all(v['minimum']>0 for v in q[41:])
        for row in q[::10]:
            w=row['width']
            r=float(start['R'])
            p=float(start['Gamma'])
            least=p
            n=12000
            for j in range(n):
                z=(j+.5)/n
                S=gate(z)
                slope=S*(1-S)*(z**-2+(1-z)**-2)
                v=float(start['rho'])*gate(1.5-2*S)
                # Leapfrog in proper distance.
                a=r+.5*w*p/n
                d0=(w*(1-p*p-a*a*v)/(2*a)-a*d*d*slope*slope/(4*w))/n
                p+=(w*(1-(p+d0/2)**2-a*a*v)/(2*a)-a*d*d*slope*slope/(4*w))/n
                r=a+.5*w*p/n
                least=min(least,p)
            assert abs(p-row['end'])<1.e-7 and abs(least-row['minimum'])<1.e-7
            assert abs(r-row['radius'])<1.e-8
        print('field range',d,'contact estimate',q[40]['width'])


if __name__=='__main__':
    check_evolution()
    check_width()
