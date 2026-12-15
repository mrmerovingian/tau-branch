"""Rational bounds for support, energy and detector margins in notes/neutral-record.md."""
from fractions import Fraction as F

ell = F(1,10000)
rmin = F('1.443')-ell
rmax = F('1.445')
outer = F('2.1')
speed = F('1.005')
r_past = F(1,2)+speed*(F('.2')+F('1.145'))
assert r_past==F('1.851725') and outer-r_past>F('.248')
assert outer+ell<F('2.799')
assert F('.4720')<(rmin/(outer+ell))**2<(rmax/outer)**2<F('.4735')
assert F('.943')-ell>2*speed*F('.2')
assert (1+F(1,10**6))*(F('.945')-2*ell)<F('.945')-ell

# Each radial volume element cancels individually under the translation.
# A second check expands and integrates the moments of a polynomial in r.
def integrate(poly,left,right):
    return sum(c*(right**(k+1)-left**(k+1))/(k+1) for k,c in enumerate(poly))


def times_linear(poly,a,b):
    return [u*a+v*b for u,v in zip(poly+[0],[0]+poly)]


def profile(left):
    out=[F(1)]
    for _ in range(4):
        out=times_linear(out,-left/ell,1/ell)
        out=times_linear(out,1+left/ell,-1/ell)
    return out


def moment(left,shift):
    poly=profile(left)
    for _ in range(2):
        poly=times_linear(poly,-shift,1)
    return integrate(poly,left,left+ell)


for k in range(21):
    s=rmin+k*ell
    assert moment(s,F(0))==moment(outer,outer-s)>0

# The strict factors below multiply ell.
assert rmin/4>F('.36')
gamma=15*ell
assert F('.36')*(1-2*gamma)/(1-gamma)/(5*F('.5'))>F('.1437')
assert 15*(F('.320')+F('.200')-F('.5')+ell)<F(1,3)
assert F('.18')/(125*F('.5'))==F('.00288')
assert F('.18')*F('.66')/(125*F('.328'))>F('.00289')
print('Two shells: 21 moment identities, energy ratio, support and detector margins verified')
