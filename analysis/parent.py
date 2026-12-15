"""Initially canonical scalar ball with one asymptotically flat end.
The two histories share the same initial data. Only domains fixed by the
interior data are compared. The signal estimate is analytic (small data).
"""
from math import pi, sin, cos, tan, atan2, sqrt, hypot
if __package__:
    from .transition import S, write
else:
    from transition import S, write

C0=.01
X0=1.13
XB=1.20
ELL=1/512
T0=-.20
DELTA=.0001


def gate(x,a,b,c,d):
    return S((x-a)/(b-a))*(1-S((x-c)/(d-c)))


def C(y):
    return 1.1*gate(-y,.04,.06,.12,.14)-3.5*gate(y,.23,.27,.52,.56)


def w(y):
    return gate(-y,.02,.035,.15,.17)+gate(y,.20,.22,.57,.59)


def rhs(y,state,active=True):
    r,b,psi,cosmic,flux=state
    mix=C(y) if active else 0.
    m=1-C0*r**4
    return mix*r-b,m*r-mix*b,sqrt(2*C0)*r**2,1/r,2*r*r


def advance(f,y,state,h):
    def inc(k,d):
        return tuple(x+d*z for x,z in zip(state,k))
    u=f(y,state)
    v=f(y+h/2,inc(u,h/2))
    z=f(y+h/2,inc(v,h/2))
    q=f(y+h,inc(z,h))
    return tuple(x+h*(a+2*b+2*c+d)/6 for x,a,b,c,d in zip(state,u,v,z,q))


def solve(n=20000):
    assert n%1000==0
    start=(1.,0.,0.,0.,0.)
    for j in range(n//5):
        start=advance(rhs,-j/n,start,-1/n)
    a=b=start
    both=[]
    for j in range(n):
        y=(j-n//5)/n
        if j%(n//1000)==0 and y<=.70:
            both.append((y,a,b))
        # In the terminal phase r=0 stops conformal time. Advance only
        # the regular pair for the last interval to avoid t=infinity.
        if y>.70:
            def pair(x,u):
                r,k=u[:2]
                return -k,r*(1-C0*r**4)
            nxt=advance(pair,y,a[:2],1/n)
            if nxt[0]<=0:
                lo,hi=0.,1/n
                for _ in range(48):
                    h=(lo+hi)/2
                    if advance(pair,y,a[:2],h)[0]>0:
                        lo=h
                    else:
                        hi=h
                return both,(y+lo,advance(pair,y,a[:2],lo)[1])
            a=nxt
        else:
            a=advance(rhs,y,a,1/n)
            b=advance(lambda x,u:rhs(x,u,False),y,b,1/n)
    raise ValueError('end not found')


def profile(y):
    # y=R/R_b. Canonical velocities and extrinsic curvature end before
    # the field begins to vary. U=0 in the vacuum plateau.
    k=1-S((y-1)/.009)
    z=(y-1.01)/.01
    d=S(z)
    dd=0 if not 0<z<1 else d*(1-d)*(z**-2+(1-z)**-2)
    return k,S(2*(1-d)-.5),-DELTA*dd/.01


def exterior(state,n=4000):
    r,b=state[:2]
    rb=sin(XB)/r
    e=r*r+b*b
    base=C0*r**6
    def coeff(y,z):
        R=rb*y
        k,u,dp=profile(y)
        gam2=1-z[0]/R+(R*b*k)**2
        rho=base*k*k+(3*e-base)*u+gam2*(dp/rb)**2/2
        return rb*R*R*rho,
    a=(rb**3*e,)
    assert n%200==0
    for i in range(n+1):
        y=1+.02*i/n
        R=y*rb
        if i%(n//200)==0:
            k,u,dp=profile(y)
            H=b*k
            gm=sqrt(1-a[0]/R+(R*H)**2)
            yield y,R,a[0],a[0]/R,gm,H,coeff(y,a)[0]/(rb*R*R),H*R-gm,H*R+gm
        a=advance(coeff,y,a,.02/n)


def ray(y,data,alpha,active):
    r,b,psi,t,fl=data
    xi=X0-alpha*ELL-(y-T0)
    mix=C(y) if active else 0.
    H=b-mix*r
    inward=H*sin(xi)-r*cos(xi)
    outward=H*sin(xi)+r*cos(xi)
    return r,H,xi,sin(xi)/r,inward,outward


def generate():
    table,(T,Hinf)=solve()
    start=table[0][1]
    ext=list(exterior(start))
    m2=ext[-1][2]
    write('parent-layer','ratio R mass2 compact Gamma H rho minus plus',ext)
    records=[]
    for y,a,b in table:
        vals=ray(y,a,3/16,True)
        control=ray(y,b,3/16,False)
        records.append((y,*vals,*control,C(y),a[1],1/(1+.01*w(y)),a[2],a[3]))
    write('parent','eta r H xi R minus plus r0 H0 xi0 R0 minus0 plus0 C Theta cs2 psi t',records)
    write('parent-ends','T Hinf Rb mass2 L',[(T,Hinf,ext[0][1],m2,10*m2)])
    stations=[]
    for j in range(101):
        D=(1+j/100)*ELL/16
        h=-D/16
        state=(0.,Hinf)
        for k in range(16):
            state=advance(lambda y,x:(-x[1],x[0]*(1-C0*x[0]**4)),T+h*k,state,h)
        centre=X0-(T-T0)
        # The middle of the allowed interval always has initial ray phase 1/8.
        stations.append((D,T-D,centre-ELL/4+2*D,centre,1/state[0],.02*D*ELL))
    write('parent-station','h eta lo hi a margin',stations)
    print('T, Hinf, start, last vacuum point',T,Hinf,start,ext[-1])
    for i in [0,100,200,650,800,900]:
        print(records[i][:13])
    print('max 2m/R',max(q[3] for q in ext),'stations',stations[0],stations[-1])


if __name__=='__main__':
    generate()
