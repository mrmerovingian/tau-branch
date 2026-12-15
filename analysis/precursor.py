"""One family of canonical potentials identical on the whole initial data range.
The causal domain of the record is unchanged. Only the central past is probed.
"""
from math import atan, cos, exp, log, pi, sin, sqrt, tan
if __package__:
    from .parent import C0, DELTA, ELL, X0, XB, advance, S, solve, write
else:
    from parent import C0, DELTA, ELL, X0, XB, advance, S, solve, write


def profile(w,beta):
    return S(1.5-2*w)+beta*S(2*w-2.5)


def crest(start,beta,n=350):
    r,h=start
    vi=3*(r*r+h*h)-C0*r**6
    def eq(w,state):
        l,z=state[:2]
        b=3-vi*profile(w,beta)*exp(-2*l)
        return (DELTA*sin(z)*sqrt(b/2),DELTA*cos(z)*(b-1)/sqrt(2*b),
                DELTA*cos(z)/sqrt(2*b))
    a=log(r*r+h*h)/2,atan(h/r),0.
    for i in range(n):
        a=advance(eq,i*1.75/n,a,1.75/n)
    l,z,s=a
    r=exp(l)*cos(z)
    lam=beta*vi/(3*r*r)
    q=1+tan(z)**2-lam
    xm=min(1.,1/sqrt(3*q))
    return s,r,r*tan(z),lam,q,xm,lam-xm+q*xm**3


def bisect_positive(f,lo,hi):
    assert f(lo)<0<f(hi)
    for j in range(54):
        mid=(lo+hi)/2
        if f(mid)>0:
            hi=mid
        else:
            lo=mid
    return (lo+hi)/2


def singularity(last,n=256):
    s,r,h,lam,q,xm,margin=last
    if margin>=0:
        return None,None
    # U=(a/a_c)^2. Stop at its first accessible positive turning point.
    U=bisect_positive(lambda v:v*v*(1-lam*v)-q,1,1/xm)
    def length(limit):
        def integrand(k):
            y=U-(k*limit/n)**2
            return 1/sqrt(U+y-lam*(U*U+U*y+y*y))
        return sum((1 if k in (0,n) else 4 if k%2 else 2)*integrand(k)
                   for k in range(n+1))*limit/(3*n)
    return s+length(sqrt(U-1))+length(sqrt(U)),sqrt(U)/r


def generate():
    start=solve()[0][0][1][:2]
    critical=bisect_positive(lambda w:crest(start,w,700)[-1],0.,1.)
    print('critical, crest',critical,crest(start,critical,700))
    rows=[]
    for i in range(501):
        beta=i/500
        a=crest(start,beta)
        s,amax=singularity(a)
        rows.append((beta,*a,s,amax))
    write('precursor','beta sc rc Hc lam q xm minimum star amax',rows)
    cuts=[]
    for x in (X0-ELL,XB):
        f=lambda w:singularity(crest(start,w,700),512)[0]-x
        b=bisect_positive(f,0.,critical-.001)
        print('time equals',x,'at beta',b)
        cuts.append(b)
    write('precursor-limits','critical core cap',[(critical,*cuts)])
    for i in (0,25,50,100,150,200,225,250,375,500):
        print(rows[i])
    print('rows with finite bang',sum(x[-1] is not None for x in rows))


if __name__=='__main__':
    generate()
