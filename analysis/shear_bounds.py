"""Outward fixed-point interval proof. No floating point in the enclosures."""
if __package__:
    from .quantum import Box,S,ONE,root
    from .vacuum import span
    from .transition import write
else:
    from quantum import Box,S,ONE,root
    from vacuum import span
    from transition import write

Z=0*ONE

class Taylor:
    """Normalized interval Taylor coefficients in a formal variable."""
    __slots__=('c',)
    def __init__(self,*values):
        self.c=values
    def __neg__(self):
        return Taylor(*[-x for x in self.c])
    def __add__(self,b):
        if isinstance(b,Taylor):
            return Taylor(*[x+y for x,y in zip(self.c,b.c)])
        return Taylor(self.c[0]+b,*self.c[1:])
    __radd__=__add__
    def __sub__(self,b):
        return self+(-b)
    def __rsub__(self,b):
        return -self+b
    def __mul__(self,b):
        a=self.c
        if not isinstance(b,Taylor):
            return Taylor(*[x*b for x in a])
        y=b.c
        return Taylor(*(sum((a[i]*y[k-i] for i in range(k+1)),Z)
                        for k in range(min(len(a),len(y)))))
    __rmul__=__mul__
    def sq(self):
        return self*self
    def __truediv__(self,b):
        if not isinstance(b,Taylor):
            return Taylor(*[x/b for x in self.c])
        a,y=self.c,b.c
        q=[]
        for k in range(min(len(a),len(y))):
            q.append((a[k]-sum((q[i]*y[k-i] for i in range(k)),Z))/y[0])
        return Taylor(*q)


def step(i,m,width,order):
    """Taylor coefficients of S(x), S'(x), S''(x) with respect to x."""
    if i<0 or i>=m:
        coeff=[ONE if i>=m else Z]+[Z]*(order+2)
    elif 2*i+width>m:
        f,a,b=step(m-i-width,m,width,order)
        return (Taylor(1-f.c[0],*[(-1)**(j+1)*x for j,x in enumerate(f.c[1:],1)]),
                Taylor(*[(-1)**j*x for j,x in enumerate(a.c)]),
                Taylor(*[(-1)**(j+1)*x for j,x in enumerate(b.c)]))
    else:
        coeff=None
    if coeff is None and 100*(i+width)<=m:
        # For 1/x >= 100 use exp(2-1/x) times a polynomial, see derivation.
        coeff=[Box(0,10**7)]+[Box(-10**7,10**7)]*(order+2)
    if coeff is None:
        x=Box(i*S,(i+width)*S)/m
        a,b=ONE/x,ONE/(1-x)
        e=(b-a).exp()
        coeff=[e/(1+e)]
        # y'=y(1-y) (x^{-2}+(1-x)^{-2})
        left,right=a*a,b*b
        t=[]
        for k in range(order+2):
            t.append((k+1)*(left+right))
            f=Taylor(*coeff)
            coeff.append((f*(1-f)*Taylor(*t)).c[k]/(k+1))
            left,right=-left*a,right*b
    return (Taylor(*coeff[:order+1]),Taylor(*[(j+1)*coeff[j+1] for j in range(order+1)]),
            Taylor(*[(j+2)*(j+1)*coeff[j+2] for j in range(order+1)]))


def gate(i,n,width,order,start,stop,back):
    m=n*(stop-start)//1000
    j=n*stop//1000-i-width if back else i-n*start//1000
    a=step(j,m,width,order)
    return tuple(Taylor(*[c*((-n if back else n)**(j+k))/(m**(j+k)) for j,c in enumerate(f.c)])
                 for k,f in enumerate(a))


def profiles(i,n,width,order):
    if i<0:
        a=gate(i,n,width,order,-140,-120,False) if i< -9*n//100 else gate(i,n,width,order,-60,-40,True)
        w=gate(i,n,width,order,-170,-150,False) if i< -8*n//100 else gate(i,n,width,order,-35,-20,True)
        return (*(11*q/10 for q in a),*w[:2])
    return (*(-7*q/2 for q in gate(i,n,width,order,230,270,False)),
            *gate(i,n,width,order,200,220,False)[:2])


def vector(p,x):
    C,C1,C2,w,w1=p
    r,B=x[:2]
    h=B-C*r
    f=(-h,(1-r.sq().sq()/100)*r-C*B)
    if len(x)==2:
        return f,()
    hp=r.sq()*(1-r.sq().sq()/100-C1-C.sq())
    g=-2*C*r
    gp=-2*r*(C1*r-C*h)
    gpp=-h*gp-2*r.sq()*(C2*r-2*C1*h-C*hp/r)
    N=r.sq().sq()*r.sq()/50
    D=N*(1+w/100)
    dp=-6*h*D+r*w1*N/100
    more,checks=rhs((r,h,hp,g,gp,gpp,N,D,dp),x[2:])
    return f+more,checks


def rhs(geo,state):
    r,h,hp,g,gp,gpp,n,d,dp=geo
    z,m,u,s,f,k=state
    k1=n-gp-4*h*g+g.sq()/2
    k2=d-n+2*gp-2*h*g-2*g.sq()
    v=1+z
    t=z*(2+z)
    t3r=z.sq()*(3+z)
    t3=3*z+t3r
    j=m+g*t3/6
    H=h+j
    vh=h*z+v*j
    L=k1+k2/4-gp
    M=3*k2/8-gp
    D=d+t*(3*(d-n)/2+gp+3*g.sq()*t/2)-3*g*h*z.sq()+6*g*v*j
    assert D.c[0].lo>0 and v.c[0].lo>0
    a1=-dp/2-3*h*(d-n)/2+g*(3*n+d)/4
    a2=-3*(dp+6*h*n-2*hp*g-2*h*gp-4*g*gp)/8-gpp/4+g*(L+M+3*g*h/2)
    num=(t*(a1+t*(a2+t*g*M))+vh*(-3*n+3*t*(g.sq()*(2+t)-k2)/2-6*g*vh)
         +g*(1+t)*(u.sq()+6*s.sq()))
    A=num/D
    N=n+t*(k2-g.sq()*(2+t))/2+4*g*vh+2*g*A
    dm=(-(2*h+g/2)*m-(r.sq()+d/6)*z-u.sq()/3-2*s.sq()
        -(2*h+g/2)*g*t3r/6-j.sq()-(z.sq()*L+t.sq()*M)/3
        -g*(h*t3r+j*t3)/2-gp*(t3r+z*t3)/6)
    vals=(A,dm,-3*H*u,-3*H*s-4*k*f/3,6*(1+f)*s,-2*k*(H+4*s))
    return tuple(a/(r*v) for a in vals),(H,D,N-2*g*v*s,N+4*g*v*s)


def expand(coeff,state,order):
    x=tuple(Taylor(z) for z in state)
    for k in range(1,order+1):
        f,checks=vector(coeff,x)
        x=tuple(Taylor(*z.c,v.c[-1]/k) for z,v in zip(x,f))
    return x,checks


def advance(state,n,i,sign,order):
    l=i if sign==1 else i-1
    prof=profiles(l,n,1,order-1)
    left,_=expand(profiles(i,n,0,order-2),state,order-1)
    def enclosure(y):
        return tuple(span(a,a+sign*z.c[0]/n) for a,z in zip(state,y))
    f,_=vector(prof,tuple(Taylor(a) for a in state))
    for _ in range(12):
        cell=tuple(Box(x.lo-(x.hi-x.lo)//3-20,x.hi+(x.hi-x.lo)//3+20) for x in enclosure(f))
        f,checks=vector(prof,tuple(Taylor(a) for a in cell))
        if all(x.lo<w.lo and w.hi<x.hi for x,w in zip(cell,enclosure(f))):
            break
    else:
        raise ArithmeticError(('enclosure',i))
    full,_=expand(prof,cell,order)
    out=tuple(sum((sign**k*u/n**k for k,u in enumerate(a.c+(b.c[-1],))),Z)
              for a,b in zip(left,full))
    return out,cell,tuple(z.c[0] for z in checks)


def propagate(n,last,order=4,refine=8,shear=500,charge=100):
    assert n>=8000 and n%2000==0 and 0<last<=27*n//100 and 2<=order<=5
    state=ONE,Z
    for i in range(0,-n//5,-1):
        state=advance(state,n,i,-1,order)[0]
    r,b=state
    u=charge*ONE/10**6
    s=shear*ONE/10**6
    a=u.sq()/6+s.sq()
    state=r,b,Z,-a/(root(b.sq()+a)-b),u,s,Z,r.sq()
    for j in range(-n//5,last):
        mult=refine if j>=23*n//100 else 1
        for i in range(j*mult,(j+1)*mult):
            state,cell,checks=advance(state,n*mult,i,1,order)
            yield i,n*mult,checks,cell

def certify(shear,charge,last,n=16000,order=4):
    # last is the endpoint times 100000.
    assert last*n%100000==0
    cells=0
    first=negative=None
    dmin=xmin=ymin=2*S
    for i,den,(h,d,x,y),cell in propagate(n,n*last//100000,order,8,shear,charge):
        cells+=1
        r,B,z,m,u,s,f,k=cell
        assert r.lo>0 and k.lo>0 and f.lo>-S and z.lo>-S and d.lo>0
        if 100*i<=-den:
            assert h.hi<0
        elif 100*i>=den:
            assert h.lo>0
        if 100*abs(i)<den:
            # In the common canonical core V is constant. Here Rnn=v² N+u²−V.
            V=3*(B.sq()+r.sq())-r.sq().sq()*r.sq()/100
            acceleration=V/3-h.sq()-2*s.sq()-((1+z).sq()*r.sq().sq()*r.sq()/50+u.sq())/3
            assert acceleration.lo>9*S//10
        if first is None and min(x.lo,y.lo)<=0:
            first=(i,den)
        if negative is None and min(x.hi,y.hi)<0:
            negative=(i+1,den)
        dmin=min(dmin,d.lo)
        xmin=min(xmin,x.lo)
        ymin=min(ymin,y.lo)
    return (shear,charge,last,n,order,cells,dmin,xmin,ymin,*(first or ('','')),*(negative or ('','')),x.lo,x.hi,y.lo,y.hi)


CASES=((0,100,23975),(400,100,23975),(500,100,23975),(0,1000,24150))
HEADER=('shear charge stop n order cells minD minN12 minN3 left left_den '
        'right right_den endL12 endH12 endL3 endH3')


def verify(case):
    data=certify(*case)
    if case[0]==500 or case[1]==1000:
        assert data[-1]<0 and data[-3]<0
        assert data[9]*100>23*data[10]
    else:
        assert data[7]>0 and data[8]>0
    return data


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Interval proof requires assertions')
    from concurrent.futures import ProcessPoolExecutor
    with ProcessPoolExecutor(max_workers=4) as pool:
        rows=list(pool.map(verify,CASES))
    write('shear-bounds',HEADER,rows)
    for row in rows:
        print(row)
