"""Cross-check the two interval certificates by direct integration.

No integration by parts here. The second derivative of the flat sampler is
computed before changing variables. K uses derivatives of C through order 3.
"""
import csv
from math import exp,pi,tan
from pathlib import Path
import sys
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'analysis'))
import vacuum


def jet(eta):
    for start,stop,y,z in ((-.14,-.12,0,1.1),(-.06,-.04,1.1,0),(.23,.27,0,-3.5)):
        if start < eta < stop:
            h=stop-start
            p=h/(eta-start)
            q=h/(stop-eta)
            b=exp(-abs(q-p))
            x=(b if q<p else 1)/(1+b)
            m=(z-y)*b/(1+b)**2
            a=(p*p+q*q)/h
            da=2*(q**3-p**3)/h**2
            dda=6*(p**4+q**4)/h**3
            return y+(z-y)*x,m*a,m*(da+(1-2*x)*a*a),m*(dda+3*(1-2*x)*a*da+(1-6*x+6*x*x)*a**3)
    return (1.1 if -.12<=eta<=-.06 else -3.5 if eta>=.27 else 0.),0.,0.,0.


def spline(t,offset):
    u=v=w=0.
    for i,n in enumerate(vacuum.WEIGHTS):
        x=50*t+7.5-i
        y=abs(x)
        if y>=2:
            continue
        scale=(n+(offset if i==20 else 0))/60000
        s=1 if x>=0 else -1
        u+=scale*(4-6*y*y+3*y**3 if y<=1 else (2-y)**3)
        v+=50*s*scale*(-12*y+9*y*y if y<=1 else -3*(2-y)**2)
        w+=2500*scale*(-12+18*y if y<=1 else 6*(2-y))
    return u,v,w


def sample(t,Y):
    r,B=Y[:2]
    c,x,y,z=jet(t)
    H=B-c*r
    dr=-H
    dB=r-.01*r**5-c*B
    d2r=x*r+c*dr-dB
    d2B=dr*(1-.05*r**4)-x*B-c*dB
    d3r=y*r+2*x*dr+c*d2r-d2B
    d3B=d2r*(1-.05*r**4)-.2*r**3*dr**2-y*B-2*x*dB-c*d2B
    d4r=z*r+3*y*dr+3*x*d2r+c*d3r-d3B
    D=-r*d2r-r*r
    X=r*r+dr*dr
    R=6*(2*dr*dr+r*r-r*d2r)
    Rp=6*(3*dr*d2r+2*r*dr-r*d3r)
    Rpp=6*(3*d2r**2+2*dr*d3r+2*dr*dr+2*r*d2r-r*d4r)
    K=-(r*r*Rpp+2*r*dr*Rp+2*R*D)/3
    out=[dr,dB]
    for delta in vacuum.OFFSETS:
        u,v,w=spline(t,delta)
        Y=tan(.5*t)
        W=2/(1+Y*Y)
        g1=(v+1.5*Y*u)/W**1.5
        g2=(w+3*Y*v+(.75+3*Y*Y)*u)/W**1.5
        cost=(W*W*(g2-Y*g1))**2/W
        a=u*u/r**4
        out.extend([a*D,a*D*X,a*K,cost])
    return out


def integrate(n):
    def add(s,k,h):
        return [a+h*b for a,b in zip(s,k)]
    def arm(ticks,sign):
        h=sign/n
        state=[1.,0.]+[0.]*8
        for j in range(ticks):
            t=j*h
            a=sample(t,state)
            b=sample(t+h/2,add(state,a,h/2))
            c=sample(t+h/2,add(state,b,h/2))
            d=sample(t+h,add(state,c,h))
            state=add(state,[i+2*j+2*k+l for i,j,k,l in zip(a,b,c,d)],h/6)
        return state
    v=add(arm(49*n//100,1),arm(19*n//100,-1),-1)
    d1,j1,p1,q1,d2,j2,p2,q2=v[2:]
    w=-p1/(p2-p1)
    bound=1.5*pi*((1-w)*d1+w*d2)/((1-w)*(q1+31*j1/60)+w*(q2+31*j2/60))
    return v[2:]+[w,bound]


def main():
    with (ROOT/'data/vacuum-window.csv').open() as f:
        rows=list(csv.DictReader(f))
    assert len(rows)==681
    for row in rows:
        for key,delta in zip('AB',vacuum.OFFSETS):
            assert abs(spline(float(row['eta']),delta)[0]-float(row[key]))<2.e-14
    with (ROOT/'data/vacuum.csv').open() as f:
        cert=list(csv.DictReader(f))
    assert len(cert)==10
    coarse=integrate(5000)
    fine=integrate(10000)
    for x,y,row in zip(coarse,fine,cert):
        assert abs(x-y)<2.e-7*max(1,abs(y)), (x,y)
        assert float(row['lo'])-2.e-8<y<float(row['hi'])+2.e-8,(y,row)
    assert int(cert[-1]['integer_lo'])*1000 > 3*vacuum.S
    print('Direct quadrature:',fine)


if __name__=='__main__':
    main()
