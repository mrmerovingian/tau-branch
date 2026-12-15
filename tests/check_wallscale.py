"""Rational enclosure of I2 and the limiting width. See notes/wall-scale.md.

The input brackets R0,p0 are independently checked by check_walldata.py.
No ordinary floating-point operation is used for an inequality.
"""
from fractions import Fraction as F
from math import isqrt, factorial, comb
from check_walldata import R0, P0


def ceil(a, b):
    return -(-a//b)


def integral():
    n, Q = 32768, 2**110
    h = F(20, n)
    assert (h*h*Q).denominator == 1
    # exp(-h) by the alternating series.
    partial = sum((-h)**i / factorial(i) for i in range(11))
    lo = (partial - h**11 / factorial(11))*Q
    hi = partial*Q
    qlo, qhi = lo.numerator//lo.denominator, ceil(hi.numerator,hi.denominator)
    assert 0 < qlo <= qhi < Q
    a = b = Q   # enclosure of Q*exp(-x)
    lower = upper = 0
    hh = int(h*h*Q)
    for j in range(n+1):
        t = 4*Q + j*j*hh
        root = isqrt(t*Q)
        dl = t + 2*root
        dh = dl + 2
        # 2 D u²/(1+u)^4 increases with u on [0,1].
        assert 0 <= a <= b <= Q
        weight = 1 if j in (0,n) else 2+2*(j%2)
        lower += weight*(2*dl*a*a*Q*Q//(Q+a)**4)
        upper += weight*ceil(2*dh*b*b*Q*Q,(Q+b)**4)
        if j != n:
            a,b = a*qlo//Q, ceil(b*qhi,Q)
    # Bound the 4th derivative of D(x) sech⁴(x/2)/8.
    deriv = (445,42,3,F(3,2),F(9,2))
    assert sum(comb(4,k)*deriv[k]*factorial(5-k) for k in range(5))/8 < 7200
    error = 800*h**4
    tail = F('469.5')*F(b,Q)**2
    assert tail < F('2e-15')
    bounds = lower*h/(3*Q)-error,upper*h/(3*Q)+error+tail
    assert F('1.63827058128') < bounds[0] < bounds[1] < F('1.63827058151')
    return bounds


def bracket():
    rlo,rhi = R0
    plo,phi = P0
    ilo,ihi = integral()
    assert F('.61')/(F('.219')-F('1.83')*F('.04')) < F('4.19')
    assert F('1.83')*F('4.19')+F('.5') < F('8.18')
    print('I2 inside', float(ilo),float(ihi))
    assert F('1.608622830') < rlo*ilo/(4*phi) < rhi*ihi/(4*plo) < F('1.608622842')
    print('leading coefficient inside',float(rlo*ilo/(4*phi)),float(rhi*ihi/(4*plo)))
    d2=F('1e-8')
    w=F('4.19')*d2
    for _ in range(2):
        small = rlo*ilo/(4*(phi+w/(2*rlo)))
        denom = plo-F('1.5')*(rhi+w)*w
        assert denom>0
        large = (rhi+w)*ihi/(4*denom)
        assert small<large and large*d2<=w
        w = large*d2
    assert F('1.60862278') < small < large < F('1.60862303')
    print('limiting width at delta=1e-4 inside',float(small*d2),float(large*d2))


if __name__=='__main__':
    bracket()
