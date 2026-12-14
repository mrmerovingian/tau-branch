"""Independent finite-distance checks with a nonsmooth extremal distortion of L."""
from pathlib import Path
from decimal import Decimal as D,localcontext
import csv

ROOT=Path(__file__).resolve().parents[1]


def chi(x):
    # Integral of 1/sqrt(1-h*a*a) with h=0.8, valid throughout the aperture.
    term=s=x
    for n in range(1,32):
        term*=D(2*n-1)*D('.8')*x*x/(2*n)
        s+=term/(2*n+1)
    return s


with localcontext() as ctx:
    ctx.prec=65
    mid=D('.035')
    eps=D('3e-6')
    with (ROOT/'data/dec-receiver.csv').open() as f:
        rows=[{k:D(v) for k,v in r.items()} for r in csv.DictReader(f)]
    assert len(rows)==6 and sum(r['threshold_separates'] for r in rows)==2
    for r in rows:
        width=r['width']
        left=chi(mid)-chi(mid-width/2)
        right=chi(mid+width/2)-chi(mid)
        calibration=width/(left+right)
        assert 0<calibration<1
        for sign in (-1,1):
            length=left*(1+sign*eps)+right*(1-sign*eps)
            assert length<r['delay_upper']
            bias=(calibration-width/length)*D('1e15')
            assert abs(bias)<r['bias_upper']
            for signal in (D('4.72'),D('1.6')):
                dr=width-length*signal*D('1e-15')
                for direction in (1,-1):
                    change=direction*D('.35e-15')*length
                    measured=(calibration-(dr+change)/(length-change))*D('1e15')
                    assert abs(measured-signal)<r['total_upper']
                    if signal==D('4.72'):
                        assert measured>=r['zero_lower']
                    else:
                        assert measured<=r['one_upper']
                    if r['threshold_separates']:
                        assert (measured>3)==(signal==D('4.72'))
    assert rows[-2]['total_upper']<D('.875')
print('Finite receiver: six widths, both signs of geometric bias and instrument errors.')
