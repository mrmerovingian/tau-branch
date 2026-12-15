"""Independent quadrature with h''' and the direct stress, and trace residuals."""
from math import exp, fsum, pi, factorial, isclose
from fractions import Fraction as F
import csv
import sys
from pathlib import Path

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from analysis.loaded import gauss,I,moments,shape,D0
from analysis.quantum import S,ONE,Box,PI


def fields(z):
    v=z+1 if z<0 else z
    cdf,q=moments(v)
    f,fp=shape(v)
    p=4*v*(1-v)
    fpp=f*((4-8*v)**2*(1-2*p)/p**4-8/p**2) if f else 0.
    if z>=0:
        return exp(.8*q),.8*cdf,.8*f/I,.8*fp/I,.8*fpp/I
    def minus_h(y):
        return (1-moments(y)[0])/(D0/.02-1.5*y)
    a=exp((1-v)*fsum(w*minus_h(v+(1-v)*x) for x,w in NODES))
    d=1/(50*D0-1.5*v)
    h=-d*(1-cdf)
    return (a,h,d*f/I+1.5*d*h,d*(fp+3*d*f)/I+4.5*d*d*h,
            d*(fpp+4.5*d*fp+13.5*d*d*f)/I+20.25*d**3*h)


def integral(start):
    result=[0.]*4
    for x,y in ((start,0),(0,1),(1,1.2)):
        for t,w in NODES:
            z=x+(y-x)*t
            a,h,d,dd,ddd=fields(z)
            v=(z-start)/(1.2-start)
            f=16*v**2*(1-v)**2
            fp=32*v*(1-v)*(1-2*v)/(1.2-start)
            fpp=32*(1-6*v+6*v*v)/(1.2-start)**2
            for j,value in enumerate((d*f*f,(fpp+h*fp)**2,d*h*h*f*f,
                                      -2*(ddd+6*d*d+3*h*dd)*f*f)):
                result[j]+=value*w*(y-x)*a**3
    return result


def atan_inv(n):
    s=sum(F((-1)**k,(2*k+1)*n**(2*k+1)) for k in range(25))
    return s-F(1,51*n**51),s


# Machin identity, rational upper/lower for the enclosed value of pi.
a,b=atan_inv(5)
c,d=atan_inv(239)
assert PI.lo<=S*(16*a-4*d)<S*(16*b-4*c)<=PI.hi
assert 2**80>S
for i in (-200,-80,-42,-3,-1,0,1,2):
    lo,hi=(i*ONE).exp().pretty()
    assert lo<=exp(i)<=hi
assert (-1*ONE).sq().lo==S and Box(-1,1).sq().lo==0

NODES=tuple(gauss(96))
A,B=integral(-1.),integral(-.5)
q=[u*B[-1]-v*A[-1] for u,v in zip(A,B)]
C=3*pi*.02**2*q[0]/(2*(q[1]+31*q[2]/60))
values=A+B+[C]
with (ROOT/'data/quantum.csv').open() as f:
    cert=list(csv.DictReader(f))
assert len(cert)==len(values)
for r,v in zip(cert,values):
    assert int(r['integer_lo'])<S*v<int(r['integer_hi'])
assert int(cert[-1]['integer_lo'])*100000>F(18,10)*S
assert A[3]<0<B[3] and C>1.8e-5
print('Integrated direct K',A[3],B[3],'combined coefficient',C)

# Independent trace certificate at the four events.
points=[]
for z in (0,.1,.5,1):
    a,h,d,dd,ddd=fields(z)
    r=6*(d+2*h*h)/.8**2
    e=24*h*h*(d+h*h)/.8**4
    b=-6*(ddd+4*d*d+7*h*dd+12*h*h*d)/.8**4
    points.append((r,b,e))
theta=points[2][1]/(points[2][1]-points[1][1])
t=(theta*points[1][2]+(1-theta)*points[2][2])/24
w=(t-1,theta,1-theta,-t)
dot=lambda x:sum(y*z for y,z in zip(w,x))
r,b,e=zip(*points)
assert max(abs(dot(x)) for x in ([1]*4,b,e))<1e-12 and abs(sum(map(abs,w))-2)<1e-12
E=dot(r)/2
k=(2*E-r[2]+e[2]/2)/b[2]
assert all(abs(x-E+k*y-z/2-(E if weight>0 else -E))<1e-11
           for (x,y,z),weight in zip(points,w))
n=256
def bound(j):
    u=F((n-2*j)**2,4*j*(n-j))
    return 1/sum(u**p/factorial(p) for p in range(6))
assert F(2,n)*sum(bound(j) for j in range(1,n//2+1))<F(608,1000)
assert isclose(E,4.10536933938,abs_tol=1e-10) and E>4
print('Minimax trace residual',E,'fraction of late core R',E/12)
