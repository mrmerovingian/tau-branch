"""Validated cubic response on the final incoming characteristic (case B).
Decimal fixed-point intervals. No floating-point evaluation or external libraries.
"""
from functools import lru_cache
from transit import save

D=10**24


class I:
    __slots__='l','h'
    def __init__(self,l,h=None):
        self.l,self.h=l,l if h is None else h
        assert self.l<=self.h
    def __add__(a,b):
        return I(a.l+b.l,a.h+b.h)
    def __neg__(a):
        return I(-a.h,-a.l)
    def __sub__(a,b):
        return I(a.l-b.h,a.h-b.l)
    def __mul__(a,b):
        p=a.l*b.l,a.l*b.h,a.h*b.l,a.h*b.h
        return I(min(p)//D,-(-max(p)//D))
    def __truediv__(a,b):
        assert b.l>0
        return a*I(D**2//b.h,-(-D**2//b.l))
    def by(a,k):
        assert k>0
        return I(a.l*k,a.h*k)
    def div(a,k):
        assert k>0
        return I(a.l//k,-(-a.h//k))
    def sq(a):
        low=0 if a.l<=0<=a.h else min(a.l*a.l,a.h*a.h)
        return I(low//D,-(-max(a.l*a.l,a.h*a.h)//D))
    def hull(a,b):
        return I(min(a.l,b.l),max(a.h,b.h))
    def absmax(a):
        return max(-a.l,a.h)
    def __repr__(a):
        return f'[{decimal(a.l)}, {decimal(a.h)}]'


def decimal(z):
    return ('-' if z<0 else '')+str(abs(z)//D)+'.'+str(abs(z)%D).zfill(24)


ONE=I(D)
ZERO=I(0)


def pi_half():
    def atan_inv(q):
        # Consecutive partial sums of the alternating series.
        out=ZERO
        for k in range(22):
            prev=out
            out=out+I(D*(-1)**k).div((2*k+1)*q**(2*k+1))
        return out.hull(prev)
    return atan_inv(5).by(8)-atan_inv(239).by(2)


def trig(x,odd):
    # Taylor at the midpoint, then |f'| <= 1 on the whole cell.
    c=(x.l+x.h)//2
    rad=max(c-x.l,x.h-c)
    assert abs(c)<2*D
    term=I(c) if odd else ONE
    total=term
    neg=-I(c).sq()
    for k in range(2+odd,34+odd,2):
        prev=total
        term=(term*neg).div(k*(k-1))
        total=total+term
    return total.hull(prev)+I(-rad,rad)


@lru_cache(maxsize=256)
def damp(v):
    # exp(-v/D). e^64 > (5/2)^64 > 10^24.
    assert v>=0
    if v>=64*D:return I(0,1)
    z=I(-v).div(128)
    term=total=ONE
    for k in range(1,23):
        prev=total
        term=(term*z).div(k)
        total=total+term
    total=total.hull(prev)
    for _ in range(7):total=total.sq()
    return total


def bump(y,center,width):
    p=(y-I(center*D//100)).sq()
    q=(width*D//100)**2//D
    if p.l>=q:return ZERO
    low=0 if p.h>=q else damp(-(-p.h*D//(q-p.h))).l
    return I(low,damp(p.l*D//(q-p.l)).h)


def integrate(infinity,n):
    assert n%2==0 and n>=128
    ai2=ONE/trig(I(15*D//100),0).sq()
    end=pi_half() if infinity else I(125*D//100)
    T=end+I(15*D//100)
    step=T.div(n)
    # Linear y=r phi is symmetric about x=T/2. z' has the opposite sign
    # on the reflected half, irrelevant for the integral of its square.
    cells=[]
    u=v=ZERO
    for j in range(n//2):
        y=T.by(n-2*j).div(n).hull(T.by(n-2*j-2).div(n) if 2*j+2<n else ZERO)
        sine=trig(y,1)
        du=ai2*sine*bump(y,130,8)
        dv=ai2*sine*bump(y,91,7)
        assert du.absmax()==0 or dv.absmax()==0
        a=u+step*du
        b=v+step*dv
        cells.append((u.hull(a),v.hull(b),du.sq(),dv.sq()))
        u,v=a,b
    J=K=ZERO
    vals=[ZERO]*4
    for j,(u,v,d2,e2) in enumerate(cells+cells[::-1]):
        if not u.absmax() and not v.absmax():continue
        x=I(step.l*j,step.h*(j+1))
        c=trig(x.by(2)-end,0)
        assert c.l>0
        jn=J+step*c*d2
        kn=K+step*c*e2
        jf=J.hull(jn)
        kf=K.hull(kn)
        J,K=jn,kn
        sinx=trig(x,1)
        r=ONE if infinity else sinx/trig(end-x,0)
        t=r+ONE/r
        factor=step/(sinx.sq()*r).by(2)
        m=t*u.sq()
        l=t*v.sq()
        pieces=[u*(m-jf),v*(m.by(3)-jf),u*(l.by(3)-kf),v*(l-kf)]
        for i,p in enumerate(pieces):
            vals[i]=vals[i]+factor*p
    # For finite arrival the observable is phi; at infinity it is phi/Omega.
    if not infinity:vals=[q*trig(end,0) for q in vals]
    return vals


def records(n=16384):
    noise=I(6*D//10)
    for end in (False,True):
        c0,c1,c2,c3=integrate(end,n)
        v1,v2,v3=noise*c1,noise.sq()*c2,noise.sq()*noise*c3
        error=v1.absmax()+v2.absmax()+v3.absmax()
        assert -c0.h>error
        for name,b in zip(('c0','c1','c2','c3','plus','minus','uniform'),
                          (c0,c1,c2,c3,c0+v1+v2+v3,-c0+v1-v2+v3,
                           -c0+I(-error,error))):
            yield dict(target='boundary' if end else 'finite',n=n,term=name,
                       lower=decimal(b.l),upper=decimal(b.h))


if __name__=='__main__':
    rows=list(records())
    for row in rows:print(*row.values())
    save('sky-tail.csv',rows)
