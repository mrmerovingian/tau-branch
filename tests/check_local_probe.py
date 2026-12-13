"""Detector density matrices, independent smearing and energy norms."""
import sys
import csv
from pathlib import Path
from math import pi, cos, sqrt, fsum, log, exp, sin
from cmath import exp as cexp

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'analysis'))
from coherent import MASS, quad, slope, pulse
from local_probe import D, moments, info


def check():
    i,h,v=moments(1024)
    # The readout can be written with the derivative on either factor.
    grid=quad(0,1,2048)
    assert abs(h-fsum(2*w*slope(2*z-1)*pulse(z) for z,w in grid))<1e-12
    tau=fsum(w*(2*slope(2*z-1))**2 for z,w in grid)
    assert abs(tau-2*i)<1e-11 and h*h<=tau*v
    # Direct transform on the positive half of the pulse. k expressed in units of 1/d.
    samples=[(z-.5,w*pulse(2*z-1)) for z,w in quad(0,1,512)]
    spec=[(k,w*k/pi*fsum(y*cos(k*x) for x,y in samples)**2) for k,w in quad(0,400,4096)]
    var=fsum(y for _,y in spec)
    assert abs(var-4.162357529/pi)<1e-7
    assert abs(fsum(k*y for k,y in spec)-2*i)<2e-7
    with (ROOT/'data/probe.csv').open() as f:
        rows=[{k:float(y) for k,y in r.items()} for r in csv.DictReader(f)]
    assert len(rows)==404
    for row in rows:
        g=row['gamma']
        assert abs(row['budget']*MASS-(row['zeta']**2*i+g*g*tau)/D)<2e-11
        # Integrate the off-diagonal elements against vacuum noise for both signs.
        if row['share'] in (0,1,50,80,100):
            elements=[]
            for b in (-1,1):
                elements.append(sum(.5*w*exp(-z*z/2)/sqrt(2*pi)*cexp(-2j*g*(b*row['mu']+sqrt(var)*z))
                                    for z,w in quad(-10,10,1024)))
            assert abs(abs(elements[0]-elements[1])-row['TV'])<2e-10
        assert row['success']<=row['limit']+2e-12<.50543
        assert abs(row['TV']-(2*row['success']-1))<2e-12
        assert (row['information']>0)==(0<row['share']<100)
        assert abs(info(row['TV'])-row['information'])<1e-14
    b=rows[50]['TV']
    assert .00934<b<.00935 and abs(info(b)-6.298435e-5)<1e-10
    print('OK — smearing, spectral energy, two density matrices, 404 energy splits')


if __name__=='__main__':
    check()
