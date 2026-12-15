"""Independent rational lower light budget and reachability test."""
from csv import DictReader
from fractions import Fraction as F
from math import factorial
from pathlib import Path

ROOT=Path(__file__).resolve().parents[1]


def verify():
    lo,hi=F(-9,32),F(30,32)
    assert (lo+hi)/2==F(21,64) and (hi-lo)/2==F(39,64)
    C=F(100001,100000)
    L=F(99999,100000)
    z=F(4,5)
    h=F(1,512)
    mu=F(1015,1000)
    start=F(9,8)
    T=F('.7736')
    xi=F('.98')-T+h*hi
    assert 0<xi<1 and xi-xi**3/6+xi**5/120<F('.207')
    assert 1-h*h*start**2>L**2
    assert 1+mu**4*h**6*start**6/300<C*C
    # Bound y/mu (sqrt(.02) < .142). Later canonical data stay above
    # the start of the canonical phase: psi is increasing, W2' <= 0.
    assert F('.142')*mu**2*h**3*start**3<F(2,10**9)
    # At launch s=3/2 the entire past of the endpoint remains in the patch.
    assert F('1.18')+h*(hi+start/L-start)+F('.002')*F('.976')<F('1.19')
    assert F('1.18')+h*(hi+F(3,2)-start+start/L-F(3,2))+F('.002')*F('.976')<F('1.19')
    short=F(39,64)**2+F(207,2000)**2
    # Solve at Delta=2
    # and separately show that a short processing delay of 1/100 still fits.
    for delay in (0,F(1,100)):
        # Z_end <= 9/8. Subtract an upper bound on any travel lost to waiting.
        reach=z/C*(1-1/sum((2*C)**i/factorial(i) for i in range(22)))-delay*start
        cap=F(9,10) if delay==0 else F(23,25)
        assert short<(reach*cap)**2
    # Initial ballistic speed .98c. Lower-bound its free displacement
    # by integrating in the fastest allowed expansion, without a delay.
    v=F(98,100)
    e4=1/sum((4*C)**i/factorial(i) for i in range(28))
    length=F(619,1000)
    assert length**2>short
    assert 0<1-C*v*length/z and (1-C*v*length/z)**2>1-v**2*(1-e4)
    with (ROOT/'data/comoving.csv').open() as f:
        data=list(DictReader(f))
    assert len(data)==600
    for j,r in enumerate(data):
        t,angle=F((j//5)+1,40),F(j%5,8)
        assert F(r['angle'])==angle and F(r['t'])==t and F(r['mid'])==F(21,64)
        # Alternating Taylor remainder at 3.00003, brackets orders 33 and 34.
        x=C*t
        a=sum((-x)**i/factorial(i) for i in range(34))
        reach=F(r['reach'])
        eps=F(1,10**14)
        assert z/C*(1-a-x**34/factorial(34))-eps<reach<z/C*(1-a)+eps
        length=F(r['span'])
        assert abs(length**2-F(39,64)**2-(angle*F('.207'))**2)<eps
        assert abs(F(r['required'])*reach-length)<eps
        if length<reach:
            v=F(r['passive'])
            assert 0<v<1
            assert abs((1-C*v*length/z)**2-(1-v*v*(1-a*a)))<eps
        else:
            assert r['passive']==''
        assert abs(F(r['margin'])-F('.9')*reach+length)<eps
    print('600 bounds on light travel, simultaneous arrival and processing margin OK')


if __name__=='__main__':
    verify()
