"""Biaxial Bianchi IX and the local scalar symbol of the 0.37 theory.

Units L=1. Clock label y is the conformal time of the reference, NOT of
the perturbed universe. Use differences to avoid losing the O(u^2,s^2) terms.
"""
from math import exp,expm1,sqrt
if __package__:
    from . import parent
    from .transition import S, write
else:
    import parent
    from transition import S, write


def ramp(y,x,d):
    """Step and two derivatives, d may be signed."""
    z=(y-x)/d
    h=S(z)
    if not 0<h<1:
        return h,0.,0.
    t=(z**-2+(1-z)**-2)/d
    return h,h*(1-h)*t,h*(1-h)*((1-2*h)*t*t+2*((1-z)**-3-z**-3)/(d*d))


def gate(y,a,b,c,d):
    return ramp(y,a,b-a) if y<c else ramp(y,d,c-d)


def jet(y,r,B):
    if y<0:
        C,C1,C2=gate(-y,.04,.06,.12,.14)
        C,C1,C2=1.1*C,-1.1*C1,1.1*C2
        w,w1,_=gate(-y,.02,.035,.15,.17)
        w1=-w1
    else:
        C,C1,C2=gate(y,.23,.27,.52,.56)
        C,C1,C2=-3.5*C,-3.5*C1,-3.5*C2
        w,w1,_=gate(y,.20,.22,.57,.59)
    H=B-C*r
    H1=r*(r*(1-.01*r**4-C1-C*C)) # dH/dphi
    g=-2*C*r
    gp=-2*r*(C1*r-C*H)
    gpp=-H*gp-2*r*r*(C2*r-2*C1*H-C*H1/r)
    N=.02*r**6
    D=N*(1+.01*w)
    Dp=-6*H*D+.01*r*w1*N
    return H,H1,g,gp,gpp,N,D,Dp


def flow(y,state,inspect=False):
    r,B,z,m,q,beta,s,u=state
    # z = v - 1, m = H - H0 - g (v^3 - 1)/6, q=log(a/a0).
    h,hp,g,gp,gpp,n,d,dp=jet(y,r,B)
    k1=n-gp-4*h*g+.5*g*g
    k2=d-n+2*gp-2*h*g-2*g*g
    v=1+z
    t=z*(2+z)
    t3=z*(3+z*(3+z))
    j=m+g*t3/6
    H=h+j
    vh=h*z+v*j
    v3h=h*t3+j*v**3
    # Rnn - Rnn0 at fixed zero acceleration, including the free field
    dr=t*(k1+k2*(.25+.375*t)-(1+t)*gp)+1.5*g*v3h+u*u
    # U=K_phi-2X K_Xphi+2X G_phiphi, difference at fixed phi
    du=t*(-.5*dp+3*(hp*g+h*gp)+1.5*g*gp)
    du+=t*t*(-.375*(dp+6*h*n-2*hp*g-2*h*gp-4*g*gp)-.25*gpp)
    D=d+t*(1.5*k2-2*gp+1.5*g*g*(2+t))+6*g*vh
    if D<=0 or v<=0:
        raise ArithmeticError(('clock',y,D,v))
    accel=(du-3*vh*(n+.5*g*g)-6*g*vh**2-1.5*k2*t*v*H
           +g*((1+t)*(dr+6*s*s)-3*(hp+h*h)*t))/D
    N=n+.5*t*(k2-g*g*(2+t))+4*g*vh+2*g*accel
    if inspect:
        # Hamiltonian residual with the background subtracted algebraically.
        f=expm1(-2*beta)
        dk=r*r*(expm1(-2*q)-exp(-2*q)*f*f*(6+4*f+f*f)/3)
        rho=t*(.5*k1+k2*(.5+.375*t)-.5*(1+t)*gp)+3*g*v3h+.5*u*u
        err=3*(2*h*j+j*j+dk-s*s)-rho
        return H,accel,D,(N-2*g*v*s)/D,(N+4*g*v*s)/D,err
    fac=1/(r*v)
    dm=-2*h*j-j*j-2*s*s-dr/3-z*hp-v*gp*t3/6
    ds=-3*H*s-4*r*r*exp(-2*q-8*beta)*expm1(6*beta)/3
    return (-h, (1-.01*r**4)*r-parent.C(y)*B, fac*accel,fac*dm,
            fac*(j-z*h),fac*s,fac*ds,-3*fac*H*u)


def start(n,s0,u0):
    r,B,*_=parent.solve(n)[0][0][1]
    a=s0*s0+u0*u0/6
    m=-a/(sqrt(B*B+a)-B)
    return r,B,0.,m,0.,0.,s0,u0


def run(n,s0,u0,end=600,stride=1,tail=None):
    assert n%1000==0
    state=start(n,s0,u0)
    err=0.
    last=n*end//1000 if tail is None else n*tail//100000
    for i in range(-n//5,last+1):
        y=i/n
        H,A,D,x,z,res=flow(y,state,True)
        err=max(err,abs(res))
        if i%(stride*n//1000)==0 or (tail and last-i<=n//250 and i%(n//40000 or 1)==0) or min(x,z)<=0:
            yield y,H,A,D,x,z,err,*state
        if (not tail and min(x,z)<=0) or i==last:
            break
        state=parent.advance(flow,y,state,1/n)


def trajectories(n=40000):
    if __package__:
        from .shear_bounds import CASES
    else:
        from shear_bounds import CASES
    for tag,(s,u,last) in enumerate((*CASES,(.1,.1,None),(10,.1,None))):
        for y,H,A,D,x,z,err,r,B,w,m,q,beta,b,vel in run(n,s/1e6,u/1e6,tail=last):
            yield tag,s,u,y,H,A,D,x,z,err,r,B,w,m,q,beta,b,vel


def thresholds(n=40000):
    for i,(y,(r,B,*_),_) in enumerate(parent.solve(n)[0]):
        H,hp,g,gp,gpp,N,D,_=jet(y,r,B)
        # Ignore tails with near-zero mixing in the plot only.
        if abs(g)>.001:
            yield y,r,g,N,D,sqrt(N*D)/(2*abs(g)),(D-sqrt(N*D))/(2*abs(g))


if __name__=='__main__':
    items=list(trajectories())
    write('shear','tag s0 u0 eta H accel D c12 c3 error r B dv m loga beta s u',items)
    pts=list(thresholds())
    write('shear-gradient','eta r g N D critical light',pts)
    print(len(items),len(pts),min(pts,key=lambda p:p[5]))
    for tag in range(6):
        group=[q for q in items if q[0]==tag]
        print(tag,len(group),group[-1][3:10])
