"""Canonical past of the 0.32 cap. No future evolution enters the interpolation.
Use conformal lookback on a flat potential, scalar displacement on its step,
then the exact solution at zero potential. See notes/past.md.
"""
from math import atan, cos, pi, sin, sqrt
if __package__:
    from .parent import C0, DELTA, ELL, X0, XB, advance, S, solve, write
else:
    from parent import C0, DELTA, ELL, X0, XB, advance, S, solve, write

EXACT=X0-ELL
K=sqrt(2*C0)


def plateau(s, state):
    r,h,x,proper=state
    return h, C0*r**5-r, K*r*r, 1/r


def drop(state, e0, n=200):
    # w = (psi(u)-psi)/Delta in [0,3/4]. p = d psi / d eta > 0.
    # The Friedmann constraint fixes p even inside the step.
    r,h,x,t=state
    def f(w,a):
        r,h=a[:2]
        v=3*e0*S(1.5-2*w)
        p2=(6*(r*r+h*h)-2*v)/(r*r)
        ds=DELTA/sqrt(p2)
        return ds*h,ds*r*(p2/2-1),ds,ds/r
    a=(r,h,0.,t)
    for i in range(n):
        a=advance(f,.75*i/n,a,.75/n)
    r,h,ds,t=a
    z=atan(h/r)
    # a^2(s)=a_max^2 cos[2(s-s_m)] after the step
    return ds,z,1/(r*sqrt(cos(z))),t


def skin(d, start, n=2400):
    r,h=start[:2]
    e=r*r+h*h
    rb=sin(XB)/r
    v0=3*e-C0*r**6
    def f(y,a):
        w=(y-1.01)/.01
        level=S(w)
        dy=0 if not 0<w<1 else level*(1-level)*(w**-2+(1-w)**-2)/.01
        radius=rb*y
        k=1-S((y-1)/.009)
        gam2=1-a[0]/radius+(radius*h*k)**2
        V=v0*S(2*(d-(DELTA+d)*level)/DELTA+1.5)
        rho=V+C0*r**6*k*k+gam2*((DELTA+d)*dy/rb)**2/2
        return rb*radius**2*rho,
    a=(rb**3*e,)
    peak=0.
    for i in range(n):
        a=advance(f,1+.02*i/n,a,.02/n)
        peak=max(peak,a[0]/(rb*(1+.02*(i+1)/n)))
    return a[0],peak


def generate():
    r,h=solve()[0][0][1][:2]
    base=(r,h,0.,0.)
    e0=r*r+h*h-C0*r**6/3
    a=base
    rows=[]
    history=[]
    for j in range(1201):
        s=j/1000
        if j<=300:
            ds,z,am,t=drop(a,e0)
            end=s+ds
            sm=end-z/2
            bang=sm+pi/4
            rows.append((s,a[2],end,z,sm,am,bang,EXACT-bang,XB-bang,
                         pi/4-atan(h/r)/2+1.495*s,
                         pi/4-atan(h/r)/2+1.5*(s+.001)))
        history.append((s,*a))
        for k in range(4):
            a=advance(plateau,s+k/4000,a,1/4000)
    write('past','u D sv zv sm amax star margin full lower upper',rows)
    curves=[]
    for s,rp,hp,x,tp in history:
        # Blank fields after a singularity. Extrapolation beyond each cap
        # is only the homogeneous reference, never an exterior measurement.
        line=[s,1/rp,hp,x,tp]
        for j in (0,220):
            u,d,sv,z,sm,am,star=rows[j][:7]
            if s>=star:
                line.extend(['',''])
            elif s<sv:
                assert s<=u
                line.extend([1/rp,hp])
            else:
                scale=am*sqrt(cos(2*(s-sm)))
                line.extend([scale,sin(2*(s-sm))/(scale*cos(2*(s-sm)))])
        curves.append(line)
    write('past-scales','s along hlong field proper a0 h0 a22 h22',curves)
    boundary=[]
    for d in (0,rows[150][1],rows[220][1],rows[300][1],.09):
        mass,peak=skin(d,base,12000)
        boundary.append((d,mass,peak))
    write('past-layer','D mass2 peak',boundary)
    print('past',rows[0],rows[150],rows[220],rows[-1])
    print('plateau at s=1.2',history[-1],'skin',boundary)


if __name__=='__main__':
    generate()
