"""Rational enclosure of the zero-frequency transfer. No floating-point tests of signs."""
from fractions import Fraction as F
import csv

from transit import DATA

K=F(213,100)
HALF=F(1,2)


class I:
    def __init__(self,x,y=None):
        self.l=F(x)
        self.r=self.l if y is None else F(y)
        assert self.l<=self.r

    def __add__(self,x):
        b=interval(x)
        return I(self.l+b.l,self.r+b.r)

    __radd__=__add__

    def __neg__(self):
        return I(-self.r,-self.l)

    def __sub__(self,x):
        return self+-interval(x)

    def __rsub__(self,x):
        return interval(x)+-self

    def __mul__(self,x):
        b=interval(x)
        p=[a*t for a in (self.l,self.r) for t in (b.l,b.r)]
        return I(min(p),max(p))

    __rmul__=__mul__

    def norm(self):
        return max(abs(self.l),abs(self.r))

    def center(self):
        return (self.l+self.r)/2


def interval(x):
    return x if isinstance(x,I) else I(x)


def plus(a,b):
    return [(a[j] if j<len(a) else 0)+(b[j] if j<len(b) else 0)
            for j in range(max(len(a),len(b)))]


def times(*args):
    p=[1]
    for b in args:
        t=[0]*(len(p)+len(b)-1)
        for i,x in enumerate(p):
            for j,y in enumerate(b):
                t[i+j]+=x*y
        p=t
    return p


def root(lo,hi,steps=240):
    def poly(x):
        return x**4-K*x**3+K
    assert poly(lo)*poly(hi)<0
    positive=poly(lo)>0
    for _ in range(steps):
        mid=(lo+hi)/2
        if (poly(mid)>0)==positive:
            lo=mid
        else:
            hi=mid
    return I(lo,hi)


def geometry():
    a,b=root(F(150,100),F(151,100)),root(F(168,100),F(169,100))
    # d=U+v, W=f Q/4. Both factors are negative between the roots.
    assert b.r**3<5 and 4*a.r<3*K<4*b.l
    # h=1+1/r is a positive supersolution in the exterior.
    x=F(168,100)
    assert (K-2)*x**4+4*K*x**3-5*K*x-11*K>0 and 12*x*x>5
    return a,b


def evaluate(p,z):
    out=0
    for a in p[::-1]:
        out=out*z+a
    return out


def coeff(a,b,i):
    return sum((a[j]*b[i-j] for j in range(max(0,i+1-len(b)),min(len(a),i+1))),F(0))


def approximation(mats,n):
    # Candidate polynomials only. Certification below is independent of
    # the algorithm used to generate them.
    a,b,c,d=[[interval(x).center() for x in p] for p in mats]
    scale=10**75
    def rnd(x):
        return F(round(x*scale),scale)
    H,J=[F(1)],[F(0)]
    dh,dj=[],[]
    for i in range(n):
        w=rnd((coeff(d,H,i)-coeff(c,dj,i))/c[0])
        dj.append(w)
        J.append(w/(i+1))
        w=rnd((coeff(b,J,i+1)-coeff(a,dh,i))/a[0])
        dh.append(w)
        H.append(w/(i+1))
    return H,J


def endpoint(a,b,outer,n):
    length=b-a
    r=[b,-length] if outer else [a,length]
    c=I(K/(a.r*b.r),K/(a.l*b.l))
    g=plus(plus(times(r,r),times([a+b-K],r)),[c])
    # a0 H' = b0 J/z, a1 J' = b1 H
    a0=times([length],[1,-1],g)
    b0=times([2],r,r,r,r)
    a1=times([2],*([r]*6))
    b1=times([length*K],plus([5],times([-1],r,r,r)))
    lo,hi=a.l,b.r
    lower0=length.l*HALF*(lo**2+(a.l+b.l-K)*lo+c.l)
    lower1=2*lo**6
    assert lower0>0 and lower1>0
    # Coarse uniform bounds sufficient in the Gronwall estimate.
    assert 2*hi**4<50*lower0 and length.r*K*(5-lo**3)<F(1,25)*lower1
    H,J=approximation((a0,b0,a1,b1),n)
    def defect(a,b,x,y,lower):
        derivative=[(i+1)*u for i,u in enumerate(x[1:])]
        p=plus(times(a,derivative),times([-1],b,y))
        return sum(interval(w).norm()*HALF**i for i,w in enumerate(p))/lower
    err=max(defect(a0,b0,H,J[1:],lower0),defect(a1,b1,J,H,lower1))
    # sup |delta H| <= (50+1)/2 exp(50/25/2) err < 77 err.
    # sup |delta J| <= (1+77/25)/2 err < 3 err.
    def band(p,scale):
        center=evaluate(p,HALF)
        return I(center-scale*err,center+scale*err)
    return band(H,77),band(J,3),err


def enclosure(n):
    a,b=geometry()
    h1,j1,e1=endpoint(a,b,True,n)
    h2,j2,e2=endpoint(a,b,False,n)
    answer=j1*h2+h1*j2
    def primitive(r):
        return K/2*(1/(2*r*r)-1/r**5)
    crude=primitive(b.l)-primitive(a.r)
    assert crude>F(12,1000) and answer.l>crude
    return answer,max(e1,e2),crude


def outward(x,digits,upper):
    unit=10**digits
    n=-((-x*unit)//1) if upper else x*unit//1
    return str(n//unit)+'.'+str(n%unit).zfill(digits)


def main():
    rows=[]
    for degree,digits in [(32,9),(56,15),(80,21)]:
        result,err,lower=enclosure(degree)
        row=[degree,outward(result.l,digits,False),outward(result.r,digits,True),
             outward(err,30,True),outward(lower,18,False)]
        rows.append(row)
        print(row)
    with (DATA/'transfer.csv').open('w',newline='') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(['degree','lower','upper','defect_upper','crude_lower'])
        w.writerows(rows)


if __name__=='__main__':
    main()
