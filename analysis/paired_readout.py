"""Exact two-position comparison in the normalised limiting problem.

No evolution at finite amplitude is inferred from a numerical fit. See
notes/paired-readout.md for the small-amplitude argument and hypotheses.
"""
from fractions import Fraction as F
from pathlib import Path
from math import floor
import csv

DATA = Path(__file__).resolve().parents[1]/'data'
L = F(999,1000)
H = F(1,512)
SIGMA = F(1,32)
REF = -F(1,8)
MEETING = F(3,8)
END = F(1,4)
W = F(43,32)  # W1 centre, in units of H


def primitive(z):
    return F(14,100)*(z - max(F(0),z-F(1,4))**2)


def bound(x):
    # Strip common to all backward cones across the whole receiver box.
    left = 1-x+2*SIGMA
    right = min(F(3,4),F(5,2)-1-x-2*SIGMA)
    assert 0<=left<right<=F(3,4)
    area = primitive(right)-primitive(left)
    # Half the Duhamel integral, mass squared H_inf^2/2, integral W1=1/8.
    d = area*L*(1-SIGMA)*H**2/(32*W**2*F(27,100))
    assert 0<d<F(1,10**8)
    # Units of 10^-12. Reserve one unit for both floors and tiny cross terms.
    units = floor(2*F(8599,10000)*d*10**12)-1
    signal_speed=(abs(x-MEETING)+SIGMA)/(1-SIGMA-END)
    ref_speed=(abs(REF-MEETING)+SIGMA)/(1-SIGMA-END)
    return dict(x=x,front_lo=left,front_hi=right,integral=area,d=d,base=units,
                budget=units-8000,v_signal=signal_speed,v_ref=ref_speed)


def main():
    results=[bound(F(i,256)) for i in range(96,233)]
    assert min(d['base'] for d in results)>0
    assert max(d['v_signal'] for d in results)<F(4,5)
    with (DATA/'paired-readout.csv').open('w',newline='') as out:
        writer=csv.DictWriter(out,fieldnames=results[0],lineterminator='\n')
        writer.writeheader()
        for row in results:
            writer.writerow({k:float(v) if isinstance(v,F) else v for k,v in row.items()})
    for d in (results[0],results[-1]):
        print({k:float(v) for k,v in d.items()})
    print('minimum x for a positive margin at both standard tolerances',
          next(d['x'] for d in results if d['budget']>0))


if __name__=='__main__':
    main()
