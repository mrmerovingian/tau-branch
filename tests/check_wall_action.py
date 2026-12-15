"""Independent Euclidean scale-factor, action and limiting FLRW checks. Uses mpmath."""
from mpmath import mp

mp.dps=45
k=1+mp.sqrt(2)
def f(w):
    return mp.sqrt(mp.cosh(2*w))+k*mp.cosh(w)-mp.sinh(w)


def potential(c,s):
    return (1-k*c-s)*(c*c-s*s)+3*((c-k)**2-(s-1)**2)


def V(t):
    return potential(mp.cos(t),mp.sin(t))


def primitive(y):
    return (-(1+k**-2)/(k+y)-1/(k*k*y)-2/k**3*mp.log(y/(k+y)))/2


def close(x,y,tol=mp.mpf('1.e-35')):
    assert abs(x-y)<tol,(x,y)


for z in map(mp.mpf,range(-4,5)):
    R=mp.sqrt(mp.cosh(2*z))
    c,s=-mp.cosh(z)/R,mp.sinh(z)/R
    y=f(z)
    p=mp.diff(f,z)
    q=mp.diff(f,z,2)
    # a=1/f, dxi=a dz, dot denotes d/dxi
    a=1/y
    adot=-p/y
    add=-q+p*p/y
    pdot2=2*y/R**3
    v=potential(c,s)
    close(adot**2,1+a*a*(pdot2/2-v)/3)
    close(add,-a*(pdot2+v)/3)
    close(q-y,1/R**3)
    for hand in (1,-1):
        sign=mp.mpf(hand)
        if hand>0 and z>=0:
            continue
        F=lambda t:mp.sqrt(mp.cosh(2*t))-k*mp.sinh(t)-sign*mp.cosh(t)
        v=potential(mp.sinh(z)/R,sign*mp.cosh(z)/R)
        # Lorentzian open Friedmann equation, k_spatial=-1
        close(3*(mp.diff(F,z)**2-F(z)**2),F(z)/R**3+v)
        assert mp.diff(F,z)<0
I=primitive(k)-primitive(1/k)
close(I,mp.quad(lambda x:1/(k+mp.sqrt(1+x*x)-x)**2,[-1,0,1]))
# On-shell Einstein equation and direct V integral on the compact solution.
iv=mp.quad(lambda z:potential(-mp.cosh(z)/mp.sqrt(mp.cosh(2*z)),mp.sinh(z)/mp.sqrt(mp.cosh(2*z)))/f(z)**4,
           [-mp.inf,-1,0,1,mp.inf])
close(iv,2*I)
th=mp.findroot(lambda x:mp.diff(V,x),3)
peak=V(th)
ratio=-3*mp.diff(V,th,2)*(1-k*mp.cos(th)-mp.sin(th))/(2*peak)
B0=8*mp.pi**2/k**2
B=B0-4*mp.pi**2*I
HM=B0-24*mp.pi**2/peak
assert 6.83189<B<6.83190 and 6.90845<HM<6.90846 and 5.5778<ratio<5.5779
assert 0<B<HM<B0
print('V_max, -Vpp/H^2, I, B, B_HM =',*[mp.nstr(x,14) for x in (peak,ratio,I,B,HM)])
