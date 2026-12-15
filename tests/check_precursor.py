"""Audit the second plateau using r,H, an extrapolated midpoint and independent
quadrature. The comparison inequalities below also cover the continuum in beta.
"""
from fractions import Fraction as F
from math import sqrt, acos, sin, cos, pi
from check_past import step, table, extrap
from check_parent_bounds import tan, sin as s_interval


def bounds():
    # On [0,7 Delta/4]. Bounds independent of numerical trajectories.
    L=F(".000175")
    assert tan(F(".226"))[1]<F(".24")
    assert F(".25")*F("2.45")*L<F(".000108")
    assert F(".01")*F(".86")**6/3-F(".000108")>F(".00124")
    assert 3*F(".00124")>F(".0037")
    assert F(".086")**2<2*F(".0037")
    assert L/F(".086")<F(".0021")
    assert F(".222")+F(".0021")<F(".225")
    assert F(".198")-2*F(".0021")>F(".193")
    assert 1+tan(F(".193"))[0]**2>F("1.037")
    assert 1+tan(F(".225"))[1]**2<F("1.054")
    assert F(".86")**2-F(".000108")>F(".739")
    assert F("1.037")*(1-F(".01")/3)>F("1.03")
    z=(1+F(".000108")/F(".739"))
    assert F("1.054")*z<F("1.055")
    assert 3*z<F("3.01")
    assert 3-F(".6")*3*z>F("1.19")
    # For the three ODEs in log rho, z, s, direct partials in z are <=1.3
    # and those in b are <=1 on [1.19,3]. Sup norm, last .5 Delta only.
    d=F(".0003")
    assert F(".00005")*(F("1.3")*d+6*d+F("3.01"))<d
    assert 2*F("1.054")*F(".24")*d<F(".0002")
    assert F("1.03")-2*F("1.055")*(1+F(".24"))*d>1
    assert F("1.037")-F(".6")*F("1.055")>F(".4")
    assert 1/(3*F(".4"))**3<F(".77")**2
    assert 1-F(".77")-F(".0002")>F(".22")
    assert F("1.054")-F(".6")*F("1.03")<F(".44")
    assert (F("1.037")-F(".44"))**2*27*F(".44")>4
    assert F("1.018")**2<F("1.037") and F("1.018")**3-1>F(".05")
    assert d<F(1,6)
    print('Uniform exit, branch separation and monotonicity bounds OK')


def state(base,beta,n=180):
    r,h=base
    V0=3*(r*r+h*h)-.01*r**6
    def eq(w,p):
        r,h=p[:2]
        V=V0*(step(1.5-2*w)+beta*step(2*w-2.5))
        v=sqrt(6*(r*r+h*h)-2*V)
        f=.0001*r/v
        return f*h,f*(v*v/(2*r)-r),f
    a=(r,h,0.)
    for x,y in [(0,.25),(.25,.75),(.75,1.25),(1.25,1.75)]:
        a=extrap(eq,x,a,y-x,n if x in (.25,1.25) else 4)
    r,h,t=a
    lam=V0*beta/(3*r*r)
    q=(r*r+h*h-V0*beta/3)/(r*r)
    m=min(1.,1/sqrt(3*q))
    return t,r,h,lam,q,m,lam-m+q*m**3


def bang(row):
    s,r,h,lam,q,m,minimum=row
    if minimum>=0:
        return None,None
    # Solve directly in x=(r/r_c)^2, not U. Then w=U/Um=cos(theta).
    lo,hi=m,1.
    for j in range(55):
        mid=(lo+hi)/2
        if lam-mid+q*mid**3>0:
            hi=mid
        else:
            lo=mid
    mu=lam/hi
    def dt(theta):
        w=cos(theta)
        return .5/sqrt(1-mu*(1+w+w*w)/(1+w))
    # Gauss-Legendre, 4 nodes per panel.
    def integrate(limit):
        h=limit/64
        return h/2*sum(b*(dt(h*(i+.5+a/2))+dt(h*(i+.5-a/2))) for i in range(64)
                     for a,b in ((.3399810435848563,.6521451548625461),
                                 (.8611363115940526,.3478548451374538)))
    return s+integrate(acos(hi))+integrate(pi/2),1/(r*sqrt(hi))


def audit():
    b=table('parent')[0]
    base=(b['r'],b['H'])
    a=table('precursor')
    assert len(a)==501
    worst=0
    prior=0
    for i,row in enumerate(a):
        beta=i/500
        y=state(base,beta)
        star,amax=bang(y)
        if star is not None:
            assert star>prior
            prior=star
        else:
            assert i>=259
        assert len(row)==10
        for k,x in zip(row,(beta,*y,star,amax)):
            if x is None:
                assert row[k] is None
            else:
                delta=abs(x-row[k])/max(1,abs(x))
                worst=max(worst,delta)
                assert delta<2.e-8,(i,k,x,row[k],delta)
    cuts=table('precursor-limits')[0]
    crit=state(base,cuts['critical'],350)
    assert abs(crit[-1])<1.e-11 and crit[-2]<1
    assert abs(27*crit[3]**2*crit[4]-4)<1.e-10
    for key,expected in [('core',1.13-1/512),('cap',1.2)]:
        assert abs(bang(state(base,cuts[key],350))[0]-expected)<1.e-9
    # Match the independent stiff solution at beta=0.
    assert abs(a[0]['star']-table('past')[0]['star'])<1.e-9
    print('501 profiles and three critical values. Max scaled error',worst)


if __name__=='__main__':
    bounds()
    audit()
