"""Rational enclosures for comparison solutions, the exterior and a late reading.
No measured background samples enter these inequalities.
"""
from fractions import Fraction as F
from math import factorial as fact

ELL=F(1,512)
halflo,halfhi=F("1.570796"),F("1.570797")


def poly(x,k,hyper=False):
    # x = angle^2, k=0 for cosine, k=1 for sine divided by angle.
    assert 0<=x<=4 and k in (0,1)
    n=14
    b=x**n/fact(2*n+k)
    v=sum((x if hyper else -x)**j/fact(2*j+k) for j in range(n))
    return (v,v+2*b) if hyper else (v,v+b)


def cos(x):
    return poly(x*x,0)


def sin(x):
    return tuple(x*v for v in poly(x*x,1))


def tan(x):
    return sin(x)[0]/cos(x)[1],sin(x)[1]/cos(x)[0]


def segment(A,p,l,u,lo,hi):
    # theta'=A+p sin(2 theta), theta(l)=Al.
    A,p,l,u,lo,hi=map(F,(A,p,l,u,lo,hi))
    h=u-l
    x=(p*p-A*A)*h*h
    m,M=poly(x,0,True)
    s,S=[h*y for y in poly(x,1,True)]
    t,T=tan(A*l)
    assert m-p*S-A*T*S>0
    lower=(t*(m+p*s)+A*s)/(M-p*s-A*t*s)
    upper=(T*(M+p*S)+A*S)/(m-p*S-A*T*S)
    assert tan(lo)[1]<lower<=upper<tan(hi)[0]
    print('comparison angle',float(lo),float(hi))


def check():
    segment("1","1.1",".04",".14",".161",".1615")
    segment(".99","3.5",".27",".52","1.2408","1.241")
    segment("1","3.5",".23",".56","1.4137","1.41372")
    assert F(".56")+halflo-F("1.41372")>F(".717")
    assert F(".52")+(halfhi-F("1.2408"))/F(".99")<F(".854")
    # Initial cut. Lower bound on r_i from the integral of p and c.
    assert (1-F(".11")-F(".002"))*cos(F(".222"))[0]>F(".86")
    assert F(".222")+F("1.20")<halflo
    assert (sin(F("1.20"))[1]/cos(F(".222"))[0])**2<F(".914")
    assert sin(F("1.20"))[0]>F(".93")
    # Gamma^2<=1+Ht^2 R^2<2 and width of the potential ramp in R.
    assert 1+(F("1.02")*tan(F(".222"))[1])**2<2
    assert 2*F(".0001")/(F(".01")*F(".93"))<F(".022")
    assert F(".022")**2<F(".001")*F(".86")**2
    assert F("1.02")**2*F(".914")*(1+F(".001")/3)<F(".952")
    # Null expansions and Raychaudhuri cost at -.10 and +.45.
    assert F("1.03")-ELL>F("1.02")
    assert sin(F("1.02"))[0]>F(".85") and cos(F("1.03"))[0]>F(".51")
    assert F(".86")*((F("1.1")+F(".099"))*F(".85")+F(".51"))>F("1.30")
    assert F(".48")-ELL>F(".47") and F("3.5")*tan(F(".47"))[0]>1
    assert tan(F("1.414"))[1]+F("3.5")<10
    # e^1.161 < 3.2, used to bound B(.56). Geometric remainder.
    x=F("1.161")
    assert sum(x**i/fact(i) for i in range(12))+2*x**12/fact(12)<F("3.2")
    assert sin(F("1.24"))[0]/F("3.2")>F(".25")
    # Backscatter before .56 and late comparison.
    q=ELL/2*(F(".76")*(2+200+F("3.5")**2+F(".01"))+F("9.2"))
    assert q<F(".169")
    assert sin(F("1.13"))[0]**2/4>F(".20")
    assert (1-q/(1-q))*F(".2")>F(".15")
    assert F(".15")*F(2,3)*F(".25")-16*F(".0003")>F(".02")
    # Switch time and domain of dependence, using even the latest T.
    v=F("1.002")
    assert F(".717")+F(".2")-ELL>v*F(".8")
    assert F("1.13")-F(".854")-F(".2")-ELL>F(".07")
    assert F("1.13")+2*ELL+(v-1)*F("1.054")+v*ELL/8<F("1.19")
    # Doubling the motion after readout still stays inside.
    assert F("1.13")+2*(v-1)*F("1.054")+2*v*ELL/8<F("1.19")
    print('q upper',float(q),'margins, comparison, domains OK')


if __name__=='__main__':
    check()
