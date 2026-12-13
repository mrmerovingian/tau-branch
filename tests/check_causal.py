"""Independent quadratures in the surface coordinate x and the exterior radius."""
from math import sqrt,fsum,exp
from itertools import product

k=2.13
c=1.5*sqrt(k)


def integral(fun,a,b,n=1024):
    assert not n%2
    h=(b-a)/n
    return h*fsum((1 if j in (0,n) else 4 if j%2 else 2)*fun(a+h*j) for j in range(n+1))/3


def metric(r):
    return 1-k/r+k/r**4


def radius(x):
    return (1+x*x)**(1/3)


def time(x):
    return integral(lambda y:1/(c*radius(y)),0,x)


def advanced(x,n=1024):
    return integral(lambda y:1/(c*(1-sqrt(k)*y/radius(y)**2)),0,x,n)


def inverse_time(eta):
    lo,hi=-2.,2.
    for _ in range(42):
        mid=(lo+hi)/2
        if time(mid)>eta:
            hi=mid
        else:
            lo=mid
    return (lo+hi)/2


def null_coordinate(eta,n):
    x=inverse_time(eta)
    # Invert r(d) by quadrature instead of marching along an outgoing ray.
    return integral(lambda r:2/metric(r),1.59,radius(x),n)-advanced(x,n)


def early(eta,n):
    x=inverse_time(eta)
    return advanced(x,n)+integral(lambda r:2/metric(r),radius(x),1.4,n)


def central_control():
    # d'Alembert formula from the odd extension of the central momentum alone.
    # Normalize by alpha. Avoid replacing the propagated wave by its target shape.
    def momentum(x):
        z=x/.04
        return 100*z*exp(1-1/(1-z*z))/(1-z*z)**2 if abs(z)<1 else 0.
    errors=[0.]*3
    for u in (.16,.38,.77):
        peak=None
        for i in range(-20,21):
            eta=u+.002*i
            assert eta+u<1.602 and eta<2-.04-u
            left,right=max(-.04,u-eta),min(.04,u+eta)
            goal=exp(1-1/(1-(i/20)**2)) if abs(i)<20 else 0.
            for j,n in enumerate((1024,2048,4096)):
                wave=.5*integral(momentum,left,right,n) if left<right else 0.
                errors[j]=max(errors[j],abs(wave-goal))
            if not i:
                peak=wave
        trials=list(product((-1,1),repeat=2))
        for mode,expected in [('central',4),('leak',2),('removed',2)]:
            matches=0
            for s,j in trials:
                recorded={'central':s*j*peak,'leak':s,'removed':0.}[mode]
                matches+=(1 if recorded>=0 else -1)==s*j
            assert matches==expected
    assert errors[0]>errors[1]>errors[2] and errors[2]<1e-11
    print('Maximum profile errors',errors)
    print('Independent central propagation at three radii and blind sign controls OK')


def check():
    central_control()
    for U,eta in [(-64,-.712733),(-32,-.702449),(-14,-.683311),(0,-.658257)]:
        for n in (4096,8192):
            left,right=(null_coordinate(eta+d,n) for d in (-.0000005,.0000005))
            assert left<U<right,(left,U,right)
    assert radius(inverse_time(.44))<1.28425
    for n in (512,2048):
        v0,v1=(early(eta,n) for eta in (.36,.44))
        v_s=advanced(sqrt(1.4**3-1),n)
        duration=sqrt(metric(1.4))*(v1-v0)
        print(v0,v1,v_s,duration)
        assert abs(v0-5.74542)<5e-6 and abs(v1-5.79755)<5e-6
        assert abs(v_s-5.85881)<5e-6 and v_s>v1
        assert abs(duration-.00947)<5e-6
    print('Four characteristic labels, early arrival and proper time OK')


if __name__=='__main__':
    check()
