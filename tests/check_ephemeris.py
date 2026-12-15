"""Check the continuous period scan by exposure integration and angular projection.
NumPy is needed only for this independent test. The generator is standard Python.
"""
from csv import DictReader
from pathlib import Path
import sys
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from analysis import holdout as ho


def read(name):
    with (ROOT/'data'/('holdout-'+name+'.csv')).open() as fp:
        return [{k:float(v) for k,v in row.items()} for row in DictReader(fp)]


def check():
    drift=read('drift')
    pieces=read('pieces')
    saved=read('orbit')
    assert len(drift)==313 and len(pieces)==312 and len(saved)==1024
    # Integral of a periodic box via its antiderivative, independently
    # of the nearest-edge formula. Compare selected records and both roots.
    for sec in (46,91):
        t,fit=ho.base_fit(sec)
        t=np.array(t)-(1565*86400+73650)
        width=ho.STEP[sec]
        series=[r for r in drift if r['sector']==sec]
        assert series[0]['low']==-.5 and series[-1]['high']==.5
        roots=[]
        for j,r in enumerate(series):
            l,h=r['low'],r['high']
            assert h>l and (not j or l==series[j-1]['high'])
            def coefficient(u):
                return (r['n0']+u*r['n1'])/(r['m0']+u*(r['m1']+u*r['m2']))
            if j:
                assert abs(coefficient(0)-prev)<1e-12
            prev=coefficient(1)
            assert r['minimum']>1
            if coefficient(0)*prev<0:
                roots.append(l-(h-l)*r['n0']/r['n1'])
            if j%11==0 or l<=0<=h or j==len(series)-1:
                for u in (0,.371,1):
                    P=86400+l+(h-l)*u
                    def total(time):
                        cycles,rem=np.divmod(time,P)
                        return cycles*(P/2)+np.minimum(rem,P/2)
                    f=(total(t+width/2)-total(t-width/2))/width
                    assert abs(fit(f.tolist())-coefficient(u))<2e-11
        if sec==91:
            np.testing.assert_allclose(roots,[.085558449,.482483646],atol=1e-8)
        else:
            assert not roots
    # On a segment the unit vector of block scores travels on a great
    # circle. Project each mask onto that arc, without solving the
    # rational derivative used in the generator.
    S=1.-2.*((np.arange(1024)[:,None]>>np.arange(10))%2)
    peaks=np.full(1024,-np.inf)
    for piece,r in zip(pieces,drift[1:]):
        x,y=[np.array([piece[k+str(i)] for i in range(10)]) for k in ['a','b']]
        assert abs(x.sum()-r['n0'])<1e-14
        assert abs(y.sum()-r['n1'])<1e-14
        z=x+y
        u=x/np.linalg.norm(x)
        v=z/np.linalg.norm(z)
        w=v-(u@v)*u
        sn=np.linalg.norm(w)
        a=S@u
        peak=np.maximum(a,S@v)
        if sn>1e-12:
            b=S@(w/sn)
            interior=(b>=0)&(b*(u@v)-a*sn<=0)
            peak[interior]=np.hypot(a[interior],b[interior])
        peaks=np.maximum(peaks,peak)
    np.testing.assert_allclose(peaks,[r['peak'] for r in saved],rtol=0,atol=1.e-10)
    assert (peaks>=peaks[0]-1e-10).sum()==590
    best=saved[0]['drift']
    piece=next(x for x in pieces if x['low']<=best<=x['high'])
    s=(best-piece['low'])/(piece['high']-piece['low'])
    point=np.array([piece['a'+str(i)]+s*piece['b'+str(i)] for i in range(10)])
    assert (S@point>=point.sum()-1e-12).sum()==180
    print('All 1024 maxima on 312 arcs and both roots checked. Tail count 590.')


if __name__=='__main__':
    check()
