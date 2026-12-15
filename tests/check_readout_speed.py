"""Differentiate the assigned positions numerically. Check the universal speed bound."""
from fractions import Fraction as F
from math import asin,sin,cos
from pathlib import Path
import csv, sys

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'analysis'))
from readout_front import trace, background, H, VALUES


def test():
    # For the certified b interval use the lower bound from check_readout_front.
    delta=F(13,16)*1000/(512*204)
    assert (F(99999,100000)-(1-delta)**3)*512*32/(33*5)>F(9,4)
    assert F(204,1000)-F(5,32*512)-F(204,1000)**3/6>F(1,5)
    T,mu=background()
    with (ROOT/'data/readout-speed.csv').open() as f:
        rows=[{k:float(v) for k,v in r.items()} for r in csv.DictReader(f)]
    assert len(rows)==533
    worst=0.
    radial_error=0.
    for b in VALUES:
        refs = list(trace(b,T,mu,m=800))
        X=.98-T+30*H/32
        angles=[asin(a[4]/a[3]*sin(X)) for a in refs]
        radii=[sin(X)/(mu*H*a[3]) for a in refs]
        times=[a[2]/mu for a in refs]
        def derivative(v,j):
            return 25*v[j]-48*v[j-1]+36*v[j-2]-16*v[j-3]+3*v[j-4]
        for j,r in enumerate((x for x in rows if x['pico']==b),60):
            speed=derivative(angles,j)/derivative([a[2] for a in refs],j)/(H*refs[j][4])
            worst=max(worst,abs(speed-r['speed']))
            rate=r['HR']+r['speed']*cos(r['xi'])
            delta=rate/r['HR']-1
            assert abs(rate-r['radius']*r['H0']*r['clock'])<1.e-10
            radial_error=max(radial_error,abs(rate-derivative(radii,j)/derivative(times,j)))
            if b>=162:
                assert r['speed']<-2.25 and r['proper']>0
            if not b:
                assert abs(speed)<1.e-8 and abs(r['clock']-1)<1.e-11
            if b==190 and j==80:
                assert abs(rate-80.724804)<1.e-6 and abs(delta+.232432547)<1.e-8
                assert abs(speed+24.95326)<.00002
                assert abs(r['time']-1.191308)<1e-6
    print('533 speed samples. Largest difference from one-sided derivative:',worst)
    print('Areal radius derivative error:',radial_error)
    assert radial_error<.0001 and worst<.0001


if __name__=='__main__':
    test()
