"""Independent checks of the comparison in notes/phase-match.md."""
from fractions import Fraction as F
from math import log
import mpmath as mp

def wall():
    mp.mp.dps=40
    h=lambda z: 2/mp.cosh(2*z)**mp.mpf('1.5')
    exact=mp.sqrt(mp.pi)*mp.gamma(mp.mpf('.75'))/mp.gamma(mp.mpf('1.25'))
    integ=mp.quad(h,[-mp.inf,-1,0,1,mp.inf])
    assert abs(exact-integ)<mp.mpf('1e-35')
    core=mp.quad(h,[-1,0,1])/integ
    bound=mp.atan(mp.sinh(1))
    assert abs(mp.quad(lambda z:1/(2*mp.cosh(z)),[-1,1])-bound)<mp.mpf('1e-35')
    for k in (1+mp.sqrt(2),3,5,1000):
        f=lambda z:mp.sqrt(mp.cosh(2*z))+k*mp.cosh(z)-mp.sinh(z)
        assert mp.quad(lambda z:k/f(z),[-1,0,1])>=bound
    print("Gradient integral, core fraction and lower width",*(mp.nstr(v,14) for v in (exact,core,bound)))

def vacua():
    crit=mp.sqrt(6)+mp.sqrt(5)
    assert abs(1-8*crit**2/(crit**2+1)**2-mp.mpf(2)/3)<mp.mpf('1e-35')
    k=F(5)
    lam=1-8*k*k/(k*k+1)**2
    x,b=F(119,169),F(1,169)
    mu=(2-lam)*x**3+2*x*x*b
    assert lam==F(119,169) and mu==F(373836239,815730721)
    assert (x+b)**2==1-x*x and b*b==1-mu/x-lam*x*x
    # Independent evaluation through the inner side, U = beta_-^2 + x^2 - 1.
    dU=2*(x+b)*(-mu/x**3+lam/2)+2*x
    assert dU==F(149978,3398759)>0
    print("Matched vacuum parameters and inner-side derivative OK")

def bh3():
    # Same flat cosmology as coupling_check.gaia. Upper endpoint is a sensitivity choice.
    from pathlib import Path
    import sys
    sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'analysis'))
    from coupling_check import gaia
    z,_,_,_=gaia()
    upper=31.11+3*.62
    assert .3610<upper/(1+z)**3<.3611
    assert 1.7990<log(upper/2.2)/log(1+z)<1.7991
    print('DR4 age sensitivity checked')

if __name__=='__main__':
    if not __debug__: raise RuntimeError('Run without -O.')
    wall()
    vacua()
    bh3()
