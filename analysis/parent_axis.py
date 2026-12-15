"""Canonical cap: a light ray through the regular centre and a readout bound.
The shaded band bounds the test-field response. It is not a PDE simulation.
"""
from math import cos, sin, exp, tan, sqrt
if __package__:
    from .transition import S,write
else:
    from transition import S,write

L=1/16384
SOURCE=1.30
SITE=.82
C=cos(SOURCE)/cos(SOURCE+3*L)


def scale2(n):
    # Integrate the smooth switch in the conformal Hubble angle.
    y,z,u=.35,-.70,0.
    step=.01/n
    def rate(t):
        return -2+2.9*S((t-.35)/.01)
    for j in range(n):
        t=y+step*j
        k1,k2,k4=rate(t),rate(t+step/2),rate(t+step)
        u+=step*(tan(z)+2*tan(z+step*k1/2)+2*tan(z+step*k2/2)+tan(z+step*k2))/6
        z+=step*(k1+4*k2+k4)/6
    assert abs(z+.7055)<2e-12
    return sqrt(cos(.7))*exp(u)


def axis(n=400):
    a2=scale2(n)
    a=1.
    z=0.
    for j in range(1061):
        y=j/500
        if y<=.35:
            z=-2*y
            a=sqrt(cos(2*y))
        elif y<.36:
            m=int(round((y-.35)*n/.01))
            def slope(t):
                return -2+2.9*S((t-.35)/.01)
            for i in range(n//5):
                h=.01/n
                t=.35+(m-n//5+i)*h
                zmid=z+h*slope(t+h/4)/2
                z+=h*(slope(t)+4*slope(t+h/2)+slope(t+h))/6
                a*=exp(h*tan(zmid))
        else:
            z=.9*y-1.0295
            a=a2*(cos(.7055)/cos(z))**(10/9)
        x=abs(SOURCE-y)
        yield y,x,z,a,a*sin(x),tan(z)*sin(x)-cos(x),tan(z)*sin(x)+cos(x)


def envelope():
    a2=scale2(400)
    for j in range(-150,451):
        p=j/100
        y=SOURCE+SITE+p*L
        z=.9*y-1.0295
        a=a2*(cos(.7055)/cos(z))**(10/9)
        scale=a*sin(SITE)
        free=-(S(1-p*p)-C*S(1-(p-3)**2))/(2*scale)
        err=550*L/scale
        yield p,y,free,free-err,free+err


if __name__=='__main__':
    points=list(axis())
    data=list(envelope())
    write('parent-axis','eta xi Z a R minus plus',points)
    write('parent-pulse','phase eta free lo hi',data)
    print('scale at .36',scale2(400),'ratio',C,'record windows',data[200],data[500])
    print('linear lower bound',min(r[3] for r in data[495:506])-max(r[4] for r in data[195:206]))
