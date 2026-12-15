"""Adversarial sampling check for the u axis in experiment/sim/evolve.cpp.

Run with python3 -B branch-tau-alias.py. No external files or dependencies.
This profile is outside the four sampled families. No 2D solve is required:
equal RK4 input values give equal axis and hence identical discrete interiors.
For a positive exact radius on [0,2], w=sin(pi*u/2) vanishing at the ends
satisfies integral(w'^2 - phi_u^2*w^2/2) = integral((w'-r'/r*w)^2) >= 0.
But (g+10*sin(2*pi*4096*u))^2 >= 50*sin(2*pi*4096*u)^2-g^2,
integral(w^2)=1, integral(w^2*sin(2*pi*4096*u)^2)=1/2, |g|<=3.39.
Thus the exact radius has a zero before u=2, independently of fine-grid estimates.
"""
from fractions import Fraction
from math import cos, pi, sin, tanh

M=4096
def wave(u):
    # sin(pi*q) reduced before multiplication by pi, zero at every integer q.
    q=2*M*u
    n=round(q)
    return 10*((-1)**n)*sin(pi*(q-n))

def draw(i=92415):
    assert i%4==3
    mask=(1<<64)-1
    s=20261215^((0x632be59bd9b4e019*(i+1))&mask)
    def pick(a,b):
        nonlocal s
        s=(s+0x9e3779b97f4a7c15)&mask
        z=((s^(s>>30))*0xbf58476d1ce4e5b9)&mask
        z=((z^(z>>27))*0x94d049bb133111eb)&mask
        return a+(b-a)*((z^(z>>31))>>11)*2**-53
    for _ in range(7):
        pick(0,1)
    r1=pick(.47,.84)
    a=pick(.048,.18)
    pick(.001,.09)
    pick(.0008,.009)
    A=pick(1.05,2)
    mu=pick(1.10,1.70)
    w=pick(.029,.078)
    pick(.1,1.6)
    phase=pick(0,2*pi)
    pre=pick(-.19,.19)
    return a,r1-a,lambda u:pre*cos(3*u+phase)+.5*A*(1+tanh((u-mu)/w))

def solve(N,add):
    r,p,g=draw()
    h=1/N
    def coeff(u):
        return -.5*(g(u)+(wave(u) if add else 0))**2
    for i in range(2*N):
        f0=coeff(i*h)
        fm=coeff((i+.5)*h)
        f1=coeff((i+1)*h)
        a1=r*f0
        b1=p
        a2=(r+h*b1/2)*fm
        b2=p+h*a1/2
        a3=(r+h*b2/2)*fm
        b3=p+h*a2/2
        a4=(r+h*b3)*f1
        b4=p+h*a3
        r+=h*(b1+2*b2+2*b3+b4)/6
        p+=h*(a1+2*a2+2*a3+a4)/6
        if r<=0:
            return 'first sampled nonpositive radius', (i+1)*h
    return r,p

if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Assertions required')
    # pi^2 < 10
    bound=Fraction(10,4)-Fraction(100,8)+Fraction(339,100)**2/2
    assert bound<0
    print('Strict upper bound on the putative nonnegative integral',bound)
    for N in (64,128,256,512,1024,2048,4096):
        assert all(wave(i/(2*N))==0 for i in range(4*N+1))
        result=solve(N,True)
        assert result==solve(N,False)
        print('N',N,'same r and slope at u=2',result)
    for N in (32768,65536,131072):
        result=solve(N,True)
        assert result[0]=='first sampled nonpositive radius'
        print('N',N,*result)
