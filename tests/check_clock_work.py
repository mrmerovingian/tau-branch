"""Rational certificate for the first ascent of the reference clock in 0.37."""
from fractions import Fraction as F
from math import isqrt

from check_focusing import arm, gate, Q
from check_parent_bounds import sin

H = F(1,512)
S0, S1 = F(18,16),F(17,16)
SLO, SHI = F(31,32),F(33,32)
MULO, MUHI = F('1.014'),F('1.015')
L = F('.99999')
Z02 = F('.02')*H**6*S0**6
ZMIN2,ZMAX2 = Z02*L**6*MULO**4,Z02*MUHI**4


def down(v):
    assert v>=0
    scale=10**35
    return F(isqrt(v.numerator*scale**2//v.denominator),scale)


def background():
    r,R,u,U,*_ = arm(False)[600]
    assert MULO**2 < u*u+r*r-R**6/300
    assert U*U+R*R-r**6/300 < MUHI**2
    assert F('.773') < F('.60')+r/MUHI and F('.60')+R/u < F('.778')
    assert L**2 < 1-(S0*H)**2
    assert 1+ZMAX2/6 < F('1.00001')**2
    assert ZMIN2/18>F('3.635e-10')**2
    assert ZMAX2/18<F('3.643e-10')**2


def friction():
    pmax,d = F('.383'),F('2.61')
    assert 1-3*L*pmax+pmax**2 < 0 and 3*L-pmax>d
    def a(p):
        return p**2/2+d*p**3/3+d*d*p**4/4
    for i in range(383):
        x = a(F(i,1000))
        assert (3*L-F(i+1,1000))*(1+x+x*x/2) > F('2.88')


def required(target, b, n=64):
    """Backward monotone recursion. Rounding of both field increments is down."""
    scale = F('2.88')*down(F('.02'))*H**3*L**2*MULO**2/3
    z = scale*(S1**3-target**3)
    for i in range(n):
        s = S1+F(i,16*n)
        delta = scale*((s+F(1,16*n))**3-s**3)
        dw = max(F(0),F(gate(i+1,n)[0]-gate(i,n)[1],Q))
        z = down((z+delta)**2+18*b*b*dw)
    return z*z/ZMAX2


def sufficient():
    assert 18*F('2e-10')**2/ZMIN2 < F('.305')
    assert (1-(SLO/S0)**3)/(3*L**3) < F('.121')
    t = F('.383')*F('.30')
    assert 1+t+t*t/2/(1-t/3)<F('1.123')
    assert 3*F('1.00001')*F('1.123')<F('3.4')
    dx = F('.121')/16
    upper = sum(F('1.123')*dx/down((1-F('3.4')*j*dx)**2-F('.305'))
                for j in range(1,17))
    assert upper<F('.295')
    print('First passage through 31/32, mu times elapsed time <',float(upper))


def delay(b, s):
    """Jensen on the ramp, exact constant on the plateau."""
    m = 18*b*b/ZMAX2
    def f(x):
        return down(1/(1-x))-1
    return L**3/s**3*((S1**3-s**3)*f(m)/3+S1**2*f(m/2)/16)


def geometry():
    xi = F('1.18')-F('.20')-F('.778')-5*H/32
    assert sin(xi)[0] > F('.20')
    assert F('.20')-SHI*H/L>F('.197')
    # Enough forward domain for the homogeneous axis on the entire rising ramp.
    assert xi-2*H>0
    assert S0*H/L<F('.0022')
    for b,s,lo in [(F('1.5e-10'),F(1),F('.0096')),
                   (F('1.9e-10'),SHI,F('.010'))]:
        delta=delay(b,s)
        worst = F(1) if s==1 else SLO
        assert delta>lo and F('.197')*lo>H*(1+F(30,32)-worst)
        print('For b >=',float(b),'and s <=',float(s),'1 - a_ref/a >',float(delta))


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('The certificate requires assertions')
    background()
    friction()
    for target,b in [(SHI,330),(F(1),325),(SLO,320)]:
        ratio = required(target,F(b,10**12))
        assert ratio>F('1.0009')
        print('Target',target,'requires b <',b,'e-12, cost ratio at that b',float(ratio))
    sufficient()
    geometry()
