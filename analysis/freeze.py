"""Sufficient signal bounds in the H=40 example.
Rational checks concern displayed inequalities, not a numerical solution of the PDE.
"""
import csv
from fractions import Fraction as F
from math import exp, factorial, log
from pathlib import Path

ROOT=Path(__file__).resolve().parents[1]


def enclosure(x):
    """Positive Taylor series with a geometric bound for the omitted tail."""
    n=18
    assert 0<=x<=1
    p=sum(x**i/factorial(i) for i in range(n+1))
    return p,p+x**(n+1)/factorial(n+1)/(1-x/(n+2))


def bounds():
    H,dt,eta,xd=40,F('.02'),F(1,4096),F('.006')
    D=F('.52404')
    assert D**2<F('.65')**3<(D+F('.00001'))**2
    low,high=enclosure(F('.4'))
    S0,S1=F('.016758'),F('.016759')
    assert S0<1/(H*high)<1/(H*low)<S1
    c0,c1=F('.0112332'),F('.0112333')
    assert c0<1/(H*high**2)<1/(H*low**2)<c1
    xlo,xhi=F('.00599'),F('.00601')
    ulo,uhi=F('.005224'),F('.005243')
    assert ulo<c0-xd-F('.000009') and c1-xd+F('.000009')<uhi
    # Lower Riemann sum for integral of the emitted shape.
    Imin=sum(2*max(0,1-F((128-2*j)**2,128*j*(128-j)))**32 for j in range(1,64))/128
    assert Imin>F('.59')
    Z=D-F('.03')
    a0=F('1.021')
    assert enclosure(F('.01')/Z)[1]<a0
    assert a0*(xhi+S1+2*dt)<F('.065')
    # Lower and upper optical Jacobian. Clear radicals by positive powers.
    k=F('1.4999')
    assert (k-1)**2*(4+F('1.5')*eta)<1
    assert (k/a0)**3*(D/(D+6))**2>F('.273')**3
    assert F('1.5')**3*(D+6)/D<4**3
    assert F('.273')*eta/6>F('.000009')
    assert xd+xlo-c1>2*eta
    assert xlo-xd+c0*(1-1/enclosure(F('.004'))[0])>0
    assert ulo-xd+c0>2*eta
    width=F('.012')
    assert xhi-xd+c1+2*eta<width
    z=F('.43')
    assert z**3<D/(D+6)
    dust=a0/D*(1-z)
    transition=a0/2*(1/Z+F('3.5')*dt/Z**2)
    assert dust<F('1.14') and dust+transition<F('2.5')
    assert H*(2*high-1)/2<40
    L=F('42.5')
    growth=enclosure(L*width)[1]
    assert L*growth<71
    assert (2*S0-c1-2*eta-(xhi-xd))**2-c1**2>F('.31')*4*S1**2
    assert 2*S1*F('2.5')*growth<F('.14')
    floor=F('.17')*F('.24')*eta*F('.295')*H/xhi
    assert floor>F('.019')
    # Independent Fourier/transport limit in freeze-linear.md.
    w=c1+2*eta
    assert w<F('.01173')
    w=F('.01173')
    assert F('1.14')*enclosure(F('1.14')*w)[1]<F('1.16')
    assert F('1.16')*enclosure(41*w)[1]<2
    assert a0*(1/D+dt/Z**2)+H*(2*high-1)<82
    assert (1-w/(2*S0))**2>F('.422')
    assert w-w**2/(2*S1)+w**3/(12*S0**2)<F('.00811')
    assert w**2/4-w**3/(12*S1)<F('.0000264')
    limit=(F('.422')-2*F('.00811')-165*F('.0000264'))*F('.273')*eta*F('.59')*H/xd
    assert limit>F('.104')
    # Reflected front. Bound each scattered contribution before summation.
    area=4*eta*F(2,3)
    assert 1/enclosure(F(1,8))[1]>F('.882')
    margin=F('.882')-(2/S0+1/ulo)*area-(F('3.5')+2*S1/ulo)*71*area
    gradient=H*margin/uhi
    assert margin>F('.21') and gradient>1500
    # Detector motion, and relocation after the first reading.
    length=F('.00001')
    ratio=(F('.5')-H*length)/(F('.5')+H*length)
    assert 1000*length*(1+ratio)>F('.019')
    assert length/low**2<F('.000009')
    assert F('.8')/H*(1/enclosure(F('.88'))[1]-1/enclosure(F(1))[0])>2*xd-c0
    return dict(floor=float(floor),limit=float(limit),gradient=float(gradient),
                margin=float(margin),gain=float(1000*length*(1+ratio)))


def late():
    # n counts e-folds since a=1 extrapolated to T=.03. These values describe
    # the motion and asymptotic sufficient bound, not the time it first applies.
    H,length,v=40,1e-5,.5
    xstar=exp(-.8)/H-.006
    ratio=(v-H*length)/(v+H*length)
    for k in range(121):
        n=k/4
        a=exp(n)
        yield dict(n=n,scale=a,offset=length/a,remaining=1/(a*H),
                   reach=1.03/(a*H),distance=.006-xstar,span=-log(ratio)/H,
                   leading=1000*length*(1+ratio)/a,sufficient=.01/a)


if __name__=='__main__':
    print(bounds())
    series=list(late())
    with (ROOT/'data/freeze.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=series[0],lineterminator='\n')
        w.writeheader()
        w.writerows(series)
