"""A cubic scalar field bounce. The background is exact, the plotted ray is a probe."""
import csv
from math import sqrt, fsum
from pathlib import Path
if __package__:
    from .quantum import Box, ONE, S, root
    from .loaded import NODES
else:
    from quantum import Box, ONE, S, root
    from loaded import NODES

ROOT = Path(__file__).resolve().parents[1]
END = 1.30
STOP = (2+sqrt(7))/3


def cubic_root(x):
    def floor_root(z):
        y = 1 << ((z.bit_length()+2)//3)
        while True:
            t = (2*y+z//(y*y))//3
            if t >= y:
                assert y**3 <= z < (y+1)**3
                return y
            y = t
    assert x.lo > 0
    return Box(floor_root(x.lo*S*S),floor_root(x.hi*S*S)+1)


def coefficients(s):
    F = 1+s*(1-2*s)
    P = 1+s*(4-3*s)
    B = 1+s*(2+5*s)
    T = 1+s*(175+s*(-21+s*(-165+70*s)))/105
    return F,P,B,T


def state(y,strict=False):
    # y=1/v decreases along the solution. lapse= -dt/dy.
    unit = ONE if strict else 1.
    v = unit/y
    s = v*v
    F,P,B,T = coefficients(s)
    six = root(6*unit) if strict else sqrt(6)
    q = 164*unit/(105*T*v)
    a = cubic_root(q) if strict else q**(1/3)
    H = -v*F/six
    Hdot = -(1+s*(3-10*s))*s*T/(2*P)
    lapse = 2*P/(six*T)
    cs = (3*(B+4*s+20*s*s)*T-B*(B-F)*P)/(3*B*P*P)
    return a,H,Hdot,lapse,cs


def certify(n=4096):
    # Outward Riemann enclosures, independent of the plotted quadrature.
    y1 = root(10*ONE/13)
    y2 = root(2*ONE)
    distances, times, potential = [], [], 0*ONE
    for a,b in ((y1,ONE),(ONE,y2),(y2,10*ONE)):
        step = (b-a)/n
        dt = dr = 0*ONE
        for i in range(n):
            y = Box((a+i*step).lo,(a+(i+1)*step).hi)
            scale,H,hd,lapse,_ = state(y,True)
            t = lapse*step
            dt += t
            dr += t/scale
            pot = (2*H.sq()+hd)*scale*t
            potential += Box(0,max(abs(pot.lo),abs(pot.hi)))
        distances.append(dr)
        times.append(dt)
    length = sum(distances)
    assert length.lo>474*S//100 and length.hi<476*S//100
    assert distances[0].lo>11*S//100 and distances[0].hi<12*S//100
    assert potential.hi<1000*S
    initial,H,_,_,_ = state(10*ONE,True)
    assert 248*S//100<initial.lo<=initial.hi<249*S//100
    assert (initial*(-H)*92/10).hi < 95*S//100
    final,hf,_,_,_ = state(y1,True)
    assert S<final.lo<=final.hi<105*S//100
    rates = []
    for y,d in ((10*ONE,length),(y2,sum(distances[:2])),(ONE,distances[0]),(y1,0*ONE)):
        a,H,*_ = state(y,True)
        rates.append(a*H*(4+d))
    assert rates[0].lo>-S and rates[1].hi<-S and rates[3].lo>2*S
    return dict(distance=length,after=distances[0],before_t=times[1]+times[2],
                after_t=times[0],potential=potential,initial=initial,final=final,
                **{f'HR_{k}':r for k,r in enumerate(rates)})


def integral(start,end,conformal=False):
    left,right = 1/sqrt(end),1/sqrt(start)
    def density(y):
        F,P,B,T = coefficients(1/(y*y))
        return 2*P/(sqrt(6)*T)*((105*T/(164*y))**(1/3) if conformal else 1)
    return (right-left)*fsum(w*density(left+x*(right-left)) for x,w in NODES)


def row(s):
    a,H,hd,_,cs = state(1/sqrt(s))
    t = integral(1,s)
    r = 4+integral(s,END,True)
    return [s,t,a,H,hd,cs,r,a*r,H*a*r]


def crossing():
    lo,hi = 1.3,1.4
    for i in range(48):
        mid = (lo+hi)/2
        if state(1/sqrt(mid))[-1] < 1:
            lo = mid
        else:
            hi = mid
    return (lo+hi)/2


if __name__=='__main__':
    for k,x in certify().items():
        print(k,x.pretty())
    for x in (.01,.5,1,END,crossing()):
        print(*row(x))
    print('curvature limit',STOP,integral(1,STOP),(164/(105*sqrt(STOP)*coefficients(STOP)[3]))**(1/3))
    with (ROOT/'data/braiding.csv').open('w',newline='') as f:
        w = csv.writer(f, lineterminator='\n')
        w.writerow('s t a H Hdot cs2 r R HR'.split())
        w.writerows(row(i/1000) for i in range(10,1301))
