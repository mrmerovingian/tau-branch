"""Complete ingoing rays on the smooth H=40 reference geometry, G=c=r_s=1.
Independent integrands for Ric(k,k)/2 and (d log R / d lambda)^2.
"""
from functools import lru_cache
from math import exp, fsum, sqrt
if __package__:
    from .loaded import D0, DELTA, I, NODES, export, flow, moments, primitive, shape, smooth_ray
else:
    from loaded import D0, DELTA, I, NODES, export, flow, moments, primitive, shape, smooth_ray

H = 40
SC, STAR = exp(-.8)/H, exp(-.4)/H
TAGS = (13, 16, 20, 25, 30, 35)
D = DELTA


@lru_cache(None)
def launch(n):
    return smooth_ray(H,.05,n)['t_i']


def ramp(t,up):
    z = t/D-int(up)
    s = moments(z)[0]
    sp = shape(z)[0]/(D*I)
    if up:
        return H*s, H*sp
    d = D0-1.5*t
    return -(1-s)/d, sp/d-1.5*(1-s)/d**2


def ray(tag, n=256):
    x = tag/1000
    end = x-SC
    assert end>0
    # comoving xi, scale, integral -h'/a, integral (h-1/R)^2/a
    def evolve(up):
        def rhs(t,xi,a,b,c):
            h,hp = ramp(t,up)
            return -1/a, h*a, hp/a, -(h-1/(xi*a))**2/a
        return rhs
    xd,ad,acc,acost = flow(evolve(True),2*D,D,(end+STAR,exp(.4),0.,0.),n)
    assert abs(ad-1)<2e-8
    xi,a0,stop,scost = flow(evolve(False),D,0,(xd,1.,0.,0.),n)
    x0 = a0*xi
    assert x0<.1
    z5 = 1+(.5-x0)/(2*D0)
    t5 = D0*(1-z5**3)/1.5

    # Trace outwards in comoving LTB radius y. Local normalisation Y5=1.
    def layer(y,t,Y,flux,cost):
        s,q = moments((y-.5)/.3)
        d = .65+.3*q
        den,dp = d**1.5,1.5*sqrt(d)*s
        z = (1-1.5*t/den)**(1/3)
        R,vel = y*z*z,-y/(den*z)
        Ry = z*z+y*t*dp/(den**2*z)
        vy = -1/(den*z)+y*dp/den**2*(1/z+.5*t/(den*z**4))
        Fy = 3*y*y*(d-y*s)/d**4
        return -Ry,vy*Y,Fy*Y/(2*R**2),Ry*Y*((vel-1)/R)**2
    ts,scale,border,bcost = flow(layer,.5,.8,(t5,1.,0.,0.),n)
    rs = (.8**1.5-1.5*ts)**(2/3)
    Y5 = 1/((1+1/sqrt(rs))*scale)
    Y0 = Y5*z5*z5
    C = Y0*a0
    # Match unit Killing energy on the exterior and the common initial slice.
    v = ts+primitive(rs)-launch(n)
    low,high = rs,10.
    for _ in range(60):
        mid = (low+high)/2
        if primitive(mid)<v:
            low=mid
        else:
            high=mid
    ri = (low+high)/2
    dust = 3*Y0/(5*D0)*(1-z5**-5)
    def inner(z):
        R = z*z*(x0+2*D0*(z-1))
        return 2*D0*Y0*(1/(D0*z**3)+1/R)**2
    dcost = (z5-1)*fsum(w*inner(1+(z5-1)*u) for u,w in NODES)
    tail = C*exp(-.4)*H*end/(end+STAR)
    flux = fsum((Y5*border,dust,C*stop,C*acc))
    cost = fsum((1/rs,Y5*bcost,dcost,C*scost,C*acost,tail))
    return dict(tag=tag,x=x,x_inf=end,r_i=ri,r_surface=rs,x0=x0,z5=z5,Y5=Y5,Y0=Y0,
                layer=Y5*border,dust=dust,stop=C*stop,rise=C*acc,flux=flux,
                exterior_cost=1/rs,layer_cost=Y5*bcost,dust_cost=dcost,
                stop_cost=C*scost,rise_cost=C*acost,tail_cost=tail,cost=cost,
                residual=abs(flux+cost))


if __name__=='__main__':
    export('balance',map(ray,TAGS))
