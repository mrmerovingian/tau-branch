"""Rational inequalities plus an independent integration in log density and angle.
The starting r,H have a separate numerical audit in check_parent_data.py.
The analytic bounds do not rely on the numerical audit.
"""
import csv
from fractions import Fraction as F
from math import atan, cos, exp, log, pi, sin, sqrt, tan, tanh
from pathlib import Path
from check_parent_bounds import sin as sin_interval, cos as cos_interval, halflo, halfhi

ROOT=Path(__file__).resolve().parents[1]/'data'


def verify_inequalities():
    # e<1, theta increases from zero, speed >=.99, past cap bound .222.
    lo,hi=F(".198"),F(".222")
    assert F(".99")*F(".20")==lo
    assert hi+F("1.20")<halflo
    assert F(".86")*cos_interval(hi+F(".301"))[0]>F(".75")*cos_interval(hi)[1]
    assert F(".1414")**2<F(".02")<F(".1415")**2
    assert F(".1414")*F(".75")**2*F(".001")>F(".000075")
    assert halflo/2+lo/2>F(".884")
    assert halfhi/2+hi/2+F(".0015")<F(".898")
    assert 2*(F(".898")-F(".84"))<F(".16")
    b=F("1.13")-F(1,512)
    assert F(".84")+F(".16")<b
    assert halfhi/2+hi/2+F("1.5")*F(".151")<b
    assert halflo/2+lo/2+F("1.495")*F(".22")>F("1.213")
    assert (halflo-hi)>F("1.34")
    assert F(".1415")*(halfhi/2-lo/2-sin_interval(2*lo)[0]/4)/F(".99")<F(".085")
    # Layer, 1.01<=y<=1.02. Bound G=y(1-M/R) from below.
    G0=F("1.01")*(1-F(".914")*F("1.01")**2)
    assert G0>F(".068")
    A=F("1.02")*F(".0901")**2/F(".01")
    assert A<F(".829")
    m=F("3")*F(".914")*F("1.02")**2-1
    assert m<F("1.86")
    assert 1-A+A**2/2-A**3/6>F(".41")
    assert G0*F(".41")-F(".0186")>F(".009")
    # A uniform past cone speed buffer is possible on the compact extension.
    assert F("1.20")/F(".995")<F("1.21")
    print('Rational lower/upper bounds and domain margins OK')


def table(name):
    with (ROOT/(name+'.csv')).open() as src:
        return [{k:None if v=='' else float(v) for k,v in line.items()}
                for line in csv.DictReader(src)]


def midpoint(fun,t,y,h,n):
    # Modified midpoint integrated over one interval.
    step=h/n
    a=y
    b=tuple(x+step*f for x,f in zip(a,fun(t,a)))
    for j in range(1,n):
        a,b=b,tuple(x+2*step*f for x,f in zip(a,fun(t+step*j,b)))
    return tuple((x+z+step*f)*.5 for x,z,f in zip(a,b,fun(t+h,b)))


def extrap(fun,t,y,h,n=4):
    a,b,c=(midpoint(fun,t,y,h,n*j) for j in (1,2,4))
    return tuple((x-20*v+64*w)/45 for x,v,w in zip(a,b,c))


def step(x):
    return 1. if x>=1 else 0. if x<=0 else .5+.5*tanh(.5/(1-x)-.5/x)


def independent():
    x=table('parent')[0]
    r,h=x['r'],x['H']
    V0=3*(r*r+h*h)-.01*r**6
    z0=atan(h/r)
    def roll(s,p):
        logR,z=p[:2]
        r=exp(logR)*cos(z)
        b=.01*r**4*cos(z)**2
        return tan(z)*b,b-1,sqrt(.02)*r*r,1/r
    def ramp(w,p):
        logR,z=p[:2]
        b=3-V0*step(1.5-2*w)*exp(-2*logR)
        factor=1.e-4*cos(z)/sqrt(2*b)
        return tan(z)*b*factor,(b-1)*factor,factor
    y=(log(r*r+h*h)/2,z0,0.,0.)
    a=table('past')
    scale=table('past-scales')
    assert len(a)==301 and len(scale)==1201
    worst=0.
    def compare(row,**vals):
        nonlocal worst
        for k,p in vals.items():
            if p is None:
                assert row[k] is None
                continue
            q=row[k]
            err=abs(p-q)/max(1.,abs(q))
            worst=max(worst,err)
            assert err<4.e-9,(k,p,q,err)
    for j,q in enumerate(scale):
        s=j/1000
        rho=exp(y[0])
        A=1/(rho*cos(y[1]))
        H=rho*sin(y[1])
        compare(q,s=s,along=A,hlong=H,field=y[2],proper=y[3])
        if j<=300:
            L,z,d=extrap(ramp,0,(*y[:2],0.),.75,256)
            m=s+d-z/2
            star=m+pi/4
            compare(a[j],u=s,D=y[2],sv=s+d,zv=z,sm=m,amax=exp(-L)/cos(z)**1.5,
                    star=star,margin=1.13-1/512-star,full=1.2-star,
                    lower=pi/4-z0/2+1.495*s,upper=pi/4-z0/2+1.5*(s+.001))
            assert a[j]['lower']<a[j]['star']<a[j]['upper']
            if j:
                assert a[j]['star']>a[j-1]['star']
        for k,u in [('0',0),('22',220)]:
            row=a[u]
            if s<row['sv']:
                a0,h0=A,H
            elif s>=row['star']:
                a0=h0=None
            else:
                ang=2*(row['star']-s)
                a0=row['amax']*sqrt(sin(ang))
                h0=1/(tan(ang)*a0)
                assert abs((h0*h0+1/a0**2)*a0**6-row['amax']**4)<1.e-11
            compare(q,**{'a'+k:a0,'h'+k:h0})
        y=extrap(roll,s,y,.001)
    layer=table('past-layer')
    rb=sin(1.2)/r
    assert len(layer)==5
    for row,offset in zip(layer,[0,a[150]['D'],a[220]['D'],a[300]['D'],.09]):
        def constraint(y,p):
            k=step((1.009-y)/.009)
            z=(y-1.01)/.01
            w=step(z)
            dp=0 if not 0<z<1 else (.0001+offset)*100*w*(1-w)*(z**-2+(1-z)**-2)
            V=V0*step(1.5+2e4*(offset*(1-w)-.0001*w))
            g=p[0]/y+(rb*y*h*k)**2
            return (1-(rb*y)**2*(V+.01*r**6*k*k)-.5*y*y*g*dp*dp,)
        g=(1-rb**2*(h*h+r*r),)
        peak=0.
        for i in range(12000):
            t=1+i/600000
            g=extrap(constraint,t,g,1/600000,2)
            peak=max(peak,1-g[0]/(1+(i+1)/600000))
        compare(row,D=offset,mass2=rb*(1.02-g[0]),peak=peak)
    print('301 step histories, 1201 time slices, 5 exterior layers. Max scaled error',worst)


if __name__=='__main__':
    verify_inequalities()
    independent()
