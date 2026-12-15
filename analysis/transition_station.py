"""Analytic sufficient locus of late detectors released at rest.
The scale factor in the last conformal interval comes from reverse RK4.
"""
from math import pi
if __package__:
    from .transition import ELL, solve, step, write
else:
    from transition import ELL, solve, step, write


def stations():
    table,(T,Hinf,psi,area)=solve()
    a0=1/table[600][1]
    x=pi/2+.8-(T+.7)
    for i in range(91):
        h=ELL*(10+i)/160
        eta=T-h
        state=(0.,Hinf,psi,area/2)
        for j in range(8):
            state=step(T-j*h/8,state,-h/8)
        a=1/state[0]
        hi=x+ELL
        width=1.25*ELL-2*h
        lo=hi-width
        yield h,eta,lo,hi,a,a0*width,a*width,.032*h*ELL


if __name__=='__main__':
    rows=list(stations())
    print(rows[0],rows[40],rows[-1],sep='\n')
    write('transition-station','h eta xlo xhi a width_start width_read margin',rows)
