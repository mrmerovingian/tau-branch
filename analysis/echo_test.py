"""Certified binary optical/IR comparisons on the recorded schedule. Requires NumPy.

Input decimals are exact. NumPy supplies only approximate rotations. All bounds
use integer endpoint arithmetic, including the check on those rotations.
"""
import csv
from fractions import Fraction
from math import isqrt
from pathlib import Path

import numpy as np

DATA = Path(__file__).resolve().parents[1] / 'data'
S = 10**68


class I:
    """Closed interval [a/S,b/S]."""
    __slots__ = 'a','b'

    def __init__(self, a, b):
        self.a,self.b = a,b

    def __neg__(self):
        return I(-self.b,-self.a)

    def __add__(self, other):
        r=iv(other)
        return I(self.a+r.a,self.b+r.b)

    __radd__=__add__

    def __sub__(self, other):
        return self+(-iv(other))

    def __rsub__(self, other):
        return iv(other)+(-self)

    def __mul__(self, other):
        r=iv(other)
        p=self.a*r.a,self.a*r.b,self.b*r.a,self.b*r.b
        return I(min(p)//S,-(-max(p)//S))

    __rmul__=__mul__

    def __truediv__(self, other):
        r=iv(other)
        assert r.a>0
        return self*I(S*S//r.b,-(-S*S//r.a))

    def __rtruediv__(self, other):
        return iv(other)/self

    def sqrt(self):
        return I(isqrt(self.a*S),isqrt(self.b*S)+1)

    def mag(self):
        v=max(abs(self.a),abs(self.b))
        return I(v,v)

    def mid(self):
        return (self.a+self.b)/(2*S)


def iv(x):
    if isinstance(x,I):
        return x
    if isinstance(x,int):
        return I(x*S,x*S)
    y=Fraction(x)*S
    return I(y.__floor__(),y.__ceil__())


def fuzz(n):
    return I(-10**(68-n),10**(68-n))


def exp(x):
    # |x|/2^k <= 1/8. Remainder <= 2*(1/8)^33/33! < 10^-65.
    k=0
    while x.mag().b>S//8:
        x=x/2
        k+=1
    z=iv(1)
    for j in range(32,0,-1):
        z=1+z*x/j
    z=z+fuzz(65)
    for _ in range(k):
        z=z*z
    return z


def atan_series(z, hyperbolic):
    # Omit powers from 99 on. At |z| <= 1/4 the tail is < 10^-58.
    assert z.mag().b<=S//4
    v=z*z if hyperbolic else -z*z
    a=iv(0)
    for j in range(97,0,-2):
        a=iv(1)/j+v*a
    return z*a+fuzz(58)


PI=16*atan_series(iv(1)/5,False)-4*atan_series(iv(1)/239,False)


def log(x):
    for _ in range(5):
        x=x.sqrt()
    return 64*atan_series((x-1)/(x+1),True)


def cossin(x):
    k=0
    while x.mag().b>S//8:
        x=x/2
        k+=1
    y=-x*x
    a=b=iv(1)
    for j in range(24,0,-2):
        a=1+y*a/(j*(j-1))
        b=1+y*b/(j*(j+1))
    # First omitted terms (degrees 26 and 27) below 10^-49.
    a,b=a+fuzz(49),x*b+fuzz(49)
    for _ in range(k):
        a,b=a*a-b*b,2*a*b
    return a,b


def normal(x):
    assert x.a>0 and x.b<3*S
    s=z=iv(1)
    for j in range(1,49):
        z=-z*x*x/(2*j)
        s+=z/(2*j+1)
    return iv(1)/2+x*(s+fuzz(26))/(2*PI).sqrt()


def posterior(rows, required):
    """Unit OU posterior including uncertainty of the unknown optical level."""
    points={Fraction(r['mjd']):r for r in rows}
    assert len(points)==len(rows)
    ax=iv('.16' if rows[0]['band']=='g' else '.08')
    steps=[]
    p,m,u=iv(1),iv(0),iv(0)
    den=num=iv(0)
    for t in sorted(set(points) | required):
        if steps:
            f=exp(iv((prev-t)/300))
            q=1-f*f*(1-p)
            steps[-1].extend([f,q,f*p/q])
            p,m,u=q,f*m,f*u
        if t in points:
            row=points[t]
            y=(iv(row['mag'])-19)/ax
            err=iv(row['err'])
            s=(err*err+iv('.0009'))/(ax*ax)
            den+=(1-u)*(1-u)/(p+s)
            num+=(1-u)*(y-m)/(p+s)
            m,u=(s*m+p*y)/(p+s),(s*u+p)/(p+s)
            p=1/(1/s+1/p)
        steps.append([t,p,m,u])
        prev=t
    keep={}
    chain=iv(1)
    for step in reversed(steps):
        t,p,m,u=step[:4]
        if len(step)>4:
            f,q,j=step[4:]
            p+=j*j*(pn-q)
            m+=j*(mn-f*m)
            u+=j*(un-f*u)
            chain*=j
        if t in required:
            keep[t]=p,m-u*num/den,u,chain
            chain=iv(1)
        pn,mn,un=p,m,u

    def cov(x,y):
        lo,hi=sorted((x,y))
        a,b=keep[lo],keep[hi]
        v=b[0]
        for u in keep:
            if lo<=u<hi:
                v*=keep[u][3]
        return v+a[2]*b[2]/den

    return lambda x:keep[x][1],cov


def predictions(opt, visits, ir, lag):
    t=[Fraction(r['mjd']) for r in visits]
    mu,cov=posterior(opt,set(t)|{u-lag for u in t})
    noise=[iv('.0016')+PI*iv(r['err'+ir[-1]])*iv(r['err'+ir[-1]])/(2*int(r['n'])) for r in visits]
    ay,rho=iv('.16'),iv('.8')
    h=[[exp(iv(-abs(x-y)/300))*ay*ay*(1-rho*rho) for x in t] for y in t]
    for offsets in ((0,),(lag,),(0,lag)):
        weight=ay*rho
        if len(offsets)==2:
            weight=weight/(2+2*exp(-iv(lag)/300)).sqrt()
        m=np.array([weight*sum(mu(x-j) for j in offsets) for x in t],dtype=object)
        c=np.array([[h[i][j]+(noise[i] if i==j else 0)
                     +weight*weight*sum(cov(x-u,y-v) for u in offsets for v in offsets)
                     for j,y in enumerate(t)] for i,x in enumerate(t)],dtype=object)
        yield m[1:]-m[0],c[1:,1:]-c[:1,1:]-c[1:,:1]+c[0,0]


def factor(a):
    n=len(a)
    l=np.full((n,n),iv(0),dtype=object)
    r=l.copy()
    for i in range(n):
        for j in range(i+1):
            x=a[i,j]-l[i,:j]@l[j,:j] if j else a[i,j]
            l[i,j]=x/l[j,j] if i!=j else x.sqrt()
        r[i,i]=1/l[i,i]
        for j in range(i):
            r[i,j]=-(l[i,:i]@r[:i,j])/l[i,i]
    return r.T@r,2*sum(log(x) for x in l.diagonal()),l


def norm(a):
    return sum(x.mag()*x.mag() for x in a.flat).sqrt()


def rotate(d,b):
    # Bound E|ell - ell_diag| in the nearest exactly orthogonal basis.
    vals,vecs=np.linalg.eigh(np.vectorize(I.mid)(d))
    q=np.vectorize(lambda x:iv(str(float(x))),otypes=[object])(vecs)
    lam=np.array([iv(str(float(t))) for t in vals],dtype=object)
    eps=norm(q.T@q-np.eye(len(lam),dtype=int).astype(object))
    assert eps.b<S
    ed=norm(q.T@d@q-np.diag(lam))+eps*(2+eps)*norm(d)
    eb=eps*norm(b)
    return lam,q.T@b,6*ed+iv(12).sqrt()*eb


def cf(t,lam,z,c):
    # Characteristic function under the normalized geometric mean density.
    re,im,x,y=iv(1),iv(0),iv(0),t*c
    for l,b in zip(lam,z):
        d=t*l
        h=1+d*d
        r=h.sqrt()
        a=((1+r)/2).sqrt()/r
        v=a*d/(1+r)
        re,im=re*a-im*v,re*v+im*a
        k=t*t*b*b/(2*h)
        x-=k
        y-=k*d
    a,v=cossin(y)
    return exp(x)*(a*re-v*im),exp(x)


def rule():
    def poly(x):
        z=x*x
        return (((6435*z-12012)*z+6930)*z-1260)*z+35
    for start,end in [(0,3),(3,7),(7,9),(9,10)]:
        a,b=iv(start)/10,iv(end)/10
        assert (poly(a)*poly(b)).b<0
        for _ in range(100):
            t=(a+b)/2
            if (poly(a)*poly(t)).b<0:
                b=t
            else:
                a=t
            assert (poly(a)*poly(b)).b<0
        u=I(a.a,b.b)
        z=u*u
        dp=u*(((51480*z-72072)*z+27720)*z-2520)/128
        w=2/((1-z)*dp*dp)
        yield -u,w
        yield u,w


NODES=list(rule())


def integral(aff,lam,z,c):
    # 64 panels, degree 15 exact on each. The weighted integrand is analytic
    # and bounded by 16 on each complex disk of radius 1/4 about a real center.
    value=iv(0)
    for i in range(64):
        for node,w in NODES:
            t=(2*i+1+node)/16
            value+=w*cf(t,lam,z,c)[0]/(iv('.25')+t*t)
    remainder=2*8*16*iv(1)/(4**16)*4/3
    tail=aff*cf(iv(8),lam,z,c)[1]/8
    err=(remainder+tail).b
    return 1-(aff*value/16+I(-err,err))/(2*PI)


def compare(zero,shift):
    m0,p0=zero
    m1,p1=shift
    h0,l0,_=factor(p0)
    h1,l1,_=factor(p1)
    v,l,_=factor((p0+p1)/2)
    delta=m1-m0
    w=v@delta
    linear=normal((w@delta)/((w@p0@w).sqrt()+(w@p1@w).sqrt()))
    aff=exp((l0+l1-2*l)/4-(w@delta)/8)
    upper=(1+(1-aff*aff).sqrt())/2
    s,_,_=factor((h0+h1)/2)
    _,_,r=factor(s)
    m=(s@(h0@m0+h1@m1))/2
    a,b=m-m0,m-m1
    c=(l0-l1+a@h0@a-b@h1@b)/2
    lam,z,slack=rotate(r.T@(h0-h1)@r,r.T@(h0@a-h1@b))
    # The Taylor bound is for the exact integrand. The error in phi(t) at
    # a real node is at most t*slack. Since t/(1/4+t^2)<=1, the positive
    # weights sum to 8, and the tail uses |phi(8)|/8, allow 9*slack.
    bound=(9*aff*slack/(2*PI)).b
    opt=integral(aff,lam,z,c)+I(-bound,bound)
    assert linear.b<opt.a<opt.b<upper.a and opt.b-opt.a<4*10**60
    return aff,linear,upper,opt


def read(file):
    with (DATA/file).open(encoding='ascii',newline='') as f:
        return list(csv.DictReader(f))


def rounded(x,up=False):
    unit=S//10**10
    a=-(-x.b//unit) if up else x.a//unit
    return f'{a//10**10}.{a%10**10:010d}'


def main():
    optical,wise=read('epochs-days.csv'),read('infrared.csv')
    result=[]
    for name,lags in [('J1028+2351',(180,260)),('J1053+3024',(240,340))]:
        visits=[v for v in wise if v['name']==name and int(v['visit'])>=9]
        assert len(visits)==13
        for band in 'gr':
            rows=[r for r in optical if r['name']==name and r['band']==band and r['mag']]
            for ir,lag in zip(('W1','W2'),lags):
                zero,pure,both=predictions(rows,visits,ir,lag)
                for mix,law in enumerate((pure,both)):
                    aff,lin,hi,p=compare(zero,law)
                    result.append(dict(name=name,optical=band,ir=ir,mix=mix,lag=lag,
                                       affinity=f'{aff.mid():.12f}',linear=rounded(lin),
                                       upper=rounded(hi,True),accuracy=f'{p.mid():.12f}',
                                       lo=rounded(p),hi=rounded(p,True),tv=f'{2*p.mid()-1:.12f}'))
                    print(name,band,ir,mix,rounded(p),rounded(p,True),flush=True)
    with (DATA/'echo-test.csv').open('w',encoding='ascii',newline='') as f:
        w=csv.DictWriter(f,result[0].keys(),lineterminator='\n')
        w.writeheader()
        w.writerows(result)


if __name__=='__main__':
    main()
