"""Check the conjugated rotation directly on the circle, away from the two corners."""
from pathlib import Path
from math import sin, cos, pi, atanh, sqrt, log2
from fractions import Fraction as Q
import sys
import csv

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'analysis'))
from radial import rotated, required, conjugate, LO, HI, ceiling
from coherent import quad
from window_bound import records, kappa_upper, eta_lower


def circle(k):
    # F/A=1+cos(theta) on [0,pi/2] and 1+(1-2k)cos(theta) beyond it.
    samples=[]
    for i,b in enumerate((1,1-2*k)):
        for theta,w in quad(i*pi/2,(i+1)*pi/2,1024):
            samples.append((2*w,1+b*cos(theta),-b*sin(theta)))
    a=sum(w/v for w,v,p in samples)/(2*pi)
    shift=sum(w*(a*p*p/v+1/(a*v)-a*v) for w,v,p in samples)/(48*pi)
    return a,shift


def check():
    assert max(r[-2] for r in records())<Q('.113703')
    assert kappa_upper(Q('12.25'))<Q('2.56') and eta_lower(Q('12.25'),4096)>Q('.96')
    for k in map(Q,('.55','.705','.85','1','1.5','2.05','3.15','4.36')):
        a,b=map(float,rotated(k))
        a1,b1=circle(float(k))
        assert 0<a-a1<2e-6 and 0<b-b1<2e-7,(k,a-a1,b-b1)
    assert required(Q('.95'))>Q('.5249') and required(Q(1))>Q('1.0149')
    for e,k,p,delta in [(Q('.113703')*5*HI/8,'1.05','.84316','.1384'),
                        (3*Q('.04')*Q('2.56')**2/(16*LO*Q('.41')),'1.2','.67583','.437'),
                        (3*Q('.04')*Q('2.13')**2/(16*LO*Q('.41')),'1.2','.65237','.509')]:
        assert conjugate(e)['ref_success']<Q(p) and conjugate(e)['delta95']>Q(delta)
        a=float(k)
        assert float(ceiling(e,Q(k))['C_upper'])>=a*a*float(e)+(a*atanh(1/a)-1)/(6*pi)
    # Full-outcome information: verify the entropy ceiling and its tangent.
    for p,limit in [(.84316,.37331),(.65237,.06807)]:
        assert 1+p*log2(p)+(1-p)*log2(1-p)<limit
        c0=2*sqrt(p*(1-p))
        slope=c0*log2(p/(1-p))/(2*(2*p-1))
        h0=-p*log2(p)-(1-p)*log2(1-p)
        for i in range(1,10000):
            z=i/10000
            h=-z*log2(z)-(1-z)*log2(1-z)
            assert h+1e-12>=h0+slope*(2*sqrt(z*(1-z))-c0)
    with (ROOT/'data/radial.csv').open() as src:
        rows=list(csv.DictReader(src))
    assert len(rows)==303
    for start in [0,101,202]:
        prev=.5
        for r in rows[start:start+101]:
            x=float(r['bound'])
            assert prev<=x<=.84316
            prev=x
            if float(r['budget']):
                e,k=map(float,(r['e'],r['k']))
                a,b=circle(k)
                z=a*e+b
                assert 0<float(r['ref_success'])-(.5+sqrt(z*(1-z)))<2e-6
    print('OK — direct windows, circle integrals, gap, QEI, energy thresholds')


if __name__=='__main__':
    check()
