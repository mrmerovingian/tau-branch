"""Regression and analytic inequalities for the expanding core and signal."""
import csv
from math import isclose, exp, sqrt, pi, inf
from pathlib import Path
import sys
from itertools import groupby

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'analysis'))
from pocket import metric, route, reach, DELTA, L, D0, RECEIVER


def near(a,b,tol=1e-7):
    assert isclose(a,b,abs_tol=tol,rel_tol=tol),(a,b)


def geometry():
    # The exterior radius and the PG shift remain exact at and beyond x=1.
    for t in (-4,-2,0,.007,.02,.055,.1):
        for x in (4,5,6):
            for val,ref in zip(metric(t,x),(1.,x,-1/sqrt(x))):
                near(val,ref,1e-14)
    for H in (18,24,40):
        for t in (.04,.1,.5):
            B,R,w=metric(t,.35,H)
            near(w,-1)
            near(B,1+48*(t-.03))
            near(R,.2)
            dx=1e-6
            d=lambda x:metric(t,x,H)
            wx=(d(.35+dx)[2]-d(.35-dx)[2])/(2*dx)
            near(48+wx,10.5)
            # E=1 and R'=−R_x on the late ingoing null geodesic in the stationary skirt.
            h=1e-5
            Rxx=(d(.55+h)[1]+d(.55-h)[1]-2*d(.55)[1])/(h*h)
            near(-2*Rxx/d(.55)[1],-200,1e-5)
            for i in range(1,101):
                x=i/100
                u=metric(t,x,H)
                assert u[0]>=1-1e-10 and u[1]>0
                if .2<=x<=.5:
                    near(u[1],.2)
                if .5<=x<=.6:
                    assert u[2]<=-1/sqrt(.6)+1e-12
            if t>=.1:
                B,R,w=d(.09)
                assert H*R>1 and w==0
            # One-sided checks at all five spatial joins.
            for x in (.1,.2,.3,.4,.5,.6):
                for v,l,r in zip(d(x),d(x-1e-10),d(x+1e-10)):
                    near(v,(l+r)/2,1e-6)
        for x in (.01,.123,.22,.36,.44,.55,.78,.92):
            for t in (0.,.02,.04):
                m=metric(t,x,H)
                for k in range(3):
                    def y(q): return metric(t+q,x,H)[k]
                    h=1e-5
                    def second(h):
                        return (2*m[k]-5*y(h)+4*y(2*h)-y(3*h))/(h*h)
                    def extrapolated(h): return (4*second(h/2)-second(h))/3
                    near(extrapolated(h),extrapolated(-h),.002)
    assert 48-2*1.875/L==10.5
    near((2*L)**(-2)-24**2,-551)


def interval():
    # Monotone endpoint bounds cover all 18 <= H <= 40; margins exceed FP roundoff.
    assert (RECEIVER+DELTA+exp(-18*.01)/18)<.073
    assert exp(DELTA/(D0-1.5*DELTA))*(.073+DELTA)<.097
    assert D0*(1-(1+.4/(2*D0))**3)/1.5<-.5
    assert 1.5*((D0+6)/D0)**(1/3)<4
    eps=1/4096
    assert RECEIVER-4*eps>.005
    assert .01*exp(-1.2)/4>eps/2
    assert exp(-18*1.49)/18<1.3e-13
    early=2/(3*D0)
    switch=1/(D0-1.5*DELTA)+3.5*DELTA/(D0-1.5*DELTA)**2
    K=2*(early+switch+80*exp(1.2))
    assert K<540 and 9/16-540*eps/(1-540*eps)>.40
    for H in (18,24,40):
        mid=route(H,.05)['t_e']
        assert route(H,.04)['t_e']<mid-eps/2<mid+eps/2<route(H,.06)['t_e']
        assert RECEIVER+reach(H,inf)<.073
    print('Volterra coefficient <=',K,'; sign margin >',9/16-540/(4096-540))


def paths():
    with (ROOT/'data/pocket-paths.csv').open() as f:
        rows=list(csv.DictReader(f))
    assert len(rows)==6736
    count=0
    for (H,tr),group in groupby(rows,lambda p:(int(p['H']),float(p['t_r']))):
        points=[(float(p['t']),float(p['R'])) for p in group]
        assert all(t<s and R>0 for (t,R),(s,_) in zip(points,points[1:]))
        metadata=route(H,tr)
        near(points[0][0],metadata['t_e'])
        near(points[0][1],4)
        near(points[100][1],metadata['x_surface'])
        near(points[300][1],metadata['x_0'])
        near(points[320][1],RECEIVER+reach(H,tr))
        if tr!=inf:
            near(points[-1][1],RECEIVER*exp(H*(tr-.03)))
        count+=1
    assert count==16
    print('Checked all 16 plotted paths and metric joins')


if __name__=='__main__':
    geometry()
    interval()
    paths()
