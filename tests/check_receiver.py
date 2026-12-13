"""Real-space expectations, independent error integral and Fourier moments."""
import csv
import sys
from math import exp, erfc, fsum, pi, sqrt
from pathlib import Path

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'analysis'))
from coherent import quad, MASS, real_space
from receiver import cost, sign_noise


def table(name):
    with (ROOT/'data'/(name+'.csv')).open() as stream:
        return [{k:v if k=='code' else float(v) for k,v in row.items()} for row in csv.DictReader(stream)]


def check():
    r=table('receiver-check')[-1]
    assert abs(real_space(512)-r['J'])<2e-7
    assert abs(r['J3_freq']-r['J3'])<3e-8
    assert abs(r['err2'])+abs(r['err4'])<1e-11
    grid=quad(0,10,4096)
    prob=[(x,w*8*x**4*exp(-x*x)/(3*sqrt(pi))) for x,w in grid]
    assert abs(fsum(w for x,w in prob)-1)<1e-13
    q2=fsum(w*x*x for x,w in prob)
    p2=fsum(w*(2/x-x)**2 for x,w in prob if x)
    assert abs(q2-2.5)+abs(p2-7/6)<1e-12
    for row in table('receiver-noise'):
        s=row['sigma']
        err=fsum(w*.5*erfc(x/(s*sqrt(2))) for x,w in prob) if s else 0
        assert abs(err-sign_noise(s))<2e-11 and abs(err+row['success']-1)<2e-11
    two,half=table('receiver')
    for row,q,p in [(two,1,1),(half,q2,p2)]:
        assert abs(row['ratio']-cost(r,q,p)['ratio'])<1e-7
        assert row['ratio']>100 and row['n_total']>=.5
    c=1-sqrt(.95*.05)
    assert abs(cost(r,c,c)['ratio']-155.57097)<1e-4
    assert abs(cost(r,1.5,1.5)['ratio']-295.34647)<1e-4
    assert 8*(c-.5)/(5*.113703)>3.969
    n=MASS*.04*r['J']/(pi*r['I'])
    for occupation,key in [(n,'P_budget'),(two['nominal'],'P_nominal'),(.5,'P_max')]:
        t=r['overlap']*sqrt(occupation)
        def density(z):
            return exp(-z*z/2)/sqrt(2*pi)*(1+t*t*(z*z-1)+2*t*sqrt(1-occupation)*z)
        assert abs(fsum(w*density(x) for x,w in grid)-two[key])<2e-11
        assert abs(fsum(w*(density(x)+density(-x)) for x,w in grid)-1)<1e-11
    print('OK — energies, Fourier transform, noise, local sign statistics')


if __name__=='__main__':
    check()
