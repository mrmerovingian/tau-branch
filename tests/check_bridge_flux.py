"""Directed rational bounds in the continuation and pressure arguments."""
from fractions import Fraction as Q
from math import factorial
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'analysis'))
from collar import proof


def expbound(x):
    # exp(x) for 0 <= x <= 1, tail bounded by a geometric series
    assert 0<=x<=1
    s=sum(x**j/factorial(j) for j in range(15))
    return s,s+x**15/factorial(15)/(1-x/16)


def check():
    proof()
    t=Q('.28')
    assert Q('.69')/Q('1.02')-Q('.85')**2/(4*Q('.88')**2)>Q('.44')
    assert 1-Q('1.44')*t**2>Q('.887')
    assert 1+Q('.04')*t-Q('.99998')*(t*t+Q('.04')*t**3/3-Q('1.56')*t**4/6)<Q('.935')
    assert Q('.04')-2*Q('.99998')*(t+Q('.02')*t*t-Q('.52')*t**3)<Q('-.50')
    assert Q('.04')-Q('2.88')*t>Q('-.77')
    assert Q('.02')*t-Q('.78')*t*t>Q('-.056')
    assert Q('.02')*t+Q('1.95')*t*t<Q('.159')
    assert Q('.02')-Q('1.56')*t>Q('-.417')
    assert Q('.02')+Q('3.9')*t<Q('1.113')
    assert Q('1.416')+Q('1.9')*Q('.43')*t<Q('1.645')
    h=Q('.09')
    lo,dw,B,r=Q('.78'),Q('1.15'),Q('.62'),Q('.002')
    assert expbound(Q('.62'))[1]<Q('1.86')
    assert 1/expbound(Q('.28'))[1]>Q('.755')
    assert r*r*(3*Q('.94')+B*B)<Q('.00002')
    assert (Q('1.86')+dw*dw/(4*lo))/lo<3
    assert 2*Q('.755')*Q('.99998')>Q('1.50')
    assert Q('.883')**2<lo
    assert (Q('1.645')+3*B*h+dw*B/(2*lo))/Q('.883')<Q('2.6')
    assert Q('.77')+Q('3.72')*h<dw
    assert Q('.887')-Q('.77')*h-Q('1.86')*h*h>lo
    assert Q('.935')-Q('.50')*h-Q('.75')*h*h<Q('.884')
    assert Q('.056')+Q('.417')*h+Q('1.69')*h*h<Q('.14')
    assert Q('.159')+Q('1.113')*h+Q('3.19')*h*h<Q('.31')
    assert Q('.43')+Q('1.645')*h+Q('.93')*h*h<B
    d=Q('.635')
    assert Q('.50')+Q('1.50')*h==d
    assert d*d/(4*Q('1.86')*Q('.884'))-r*r*B*B/3>Q('.06')
    assert 2*Q('.884')*Q('2.6')/d<8
    assert r*r*(3+(1+8/expbound(Q(1))[0])**2)<Q('.00008')
    c=Q('.99998')
    assert 1-Q(11,3)*r*r>c
    base=1+1/Q('.06')
    # base^(1/c) <= base * exp(3*(1/c-1)), since exp(3)>base.
    assert expbound(Q(1))[0]**3>base
    assert dw*base*expbound(3*(1/c-1))[1]<21
    assert t+h+Q('.884')/d<Q('1.763')
    assert Q('.20')+2*Q('1.763')<4
    assert (21-d)/(21+d)<Q('.942')
    for z,y,a,b in [(Q('.00013'),Q('.989'),Q('1.0201'),Q('1.002')),
                    (Q('.06'),Q('.792'),Q('.884'),Q('1.80'))]:
        assert 3*(1+z)*y*y-2*y**3>1
        assert 1/(a*y**2)-Q(11,3)*r**2>b
    print('Rational inequalities verified through t=0.37, r→0 and both stress bounds.')


if __name__=='__main__':
    check()
