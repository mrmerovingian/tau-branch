"""A finite contracting phase followed by a canonical Einstein–scalar future.
The plotted radial ray is a background characteristic. proof() uses integer enclosures.
"""
import csv
from math import sqrt, exp, asinh, atanh, fsum
from pathlib import Path
if __package__:
    from .quantum import Box, ONE, S, root
    from .loaded import gauss
else:
    from quantum import Box, ONE, S, root
    from loaded import gauss

ROOT = Path(__file__).resolve().parents[1]
ZERO = 0*ONE
YD = 9/16
NODES = tuple(gauss(8))


def cut_edge(z):
    if z<=0:
        return ONE
    if 2*z>S:
        return 1-cut_edge(S-z)
    exponent = ONE/Box(S-z,S-z)-ONE/Box(z,z)
    return ONE/(1+exponent.exp())


def q_interval(y):
    x = y*8-3
    z = y*16-8
    step = Box(cut_edge(z.hi).lo,cut_edge(z.lo).hi)
    return (140-59*x.sq()-x)*step/80


def distance(c,left,right,n):
    total = ZERO
    for i in range(n):
        z = Box(i*S//n,-(-(i+1)*S//n))
        x = left+z*(right-left)
        total += ONE/root(1+c*x.sq().sq()*x.sq())
    return total*(right-left)/n


def proof(n=2048):
    loga,eta = ZERO,ZERO
    table = {}
    for j in range(4,9):
        for i in range(n):
            y = Box((j*n+i)*S//(16*n),-(-(j*n+i+1)*S//(16*n)))
            q = q_interval(y)
            assert (3*(1-y.sq())-q).lo>0
            H = (1-q)/y
            dt = ONE/(48*n*(1-y.sq()))
            step = H*dt
            all_logs = loga+Box(min(step.lo,0),max(step.hi,0))
            eta += dt*(-all_logs).exp()
            loga += step
        table[j+1] = (loga.exp(),eta)
    ad = table[9][0]
    c = ad.sq()*ad.sq().sq()*175/81
    xf = ONE/5
    d = eta+distance(c,xf,ONE/ad,n)
    future = distance(c,ZERO,xf,n)
    assert 943*S//1000<d.lo<=d.hi<945*S//1000
    assert 199*S//1000<future.lo<=future.hi<S//5
    assert 874*S//1000<table[8][0].lo and table[8][0].hi<876*S//1000
    ri = ONE/2+d
    peak = -2*table[6][0]*(ri-table[6][1])
    arrival = root(1+c/15625)*5/2
    assert peak.hi<-25*S//10 and arrival.lo>25*S//10
    assert (ri+102*(d+future)/100).hi<28*S//10
    assert (d-204*future/100).lo>5*S//10
    return dict(ab=table[8][0],ad=ad,c=c,d=d,tail=future,total=d+future,peak=peak,arrival=arrival)


def cut(z):
    if z<=0:
        return 1.
    if z>=1:
        return 0.
    if z>.5:
        return 1-cut(1-z)
    return 1/(1+exp(1/(1-z)-1/z))


def early(y):
    x = 8*y-3
    step = cut(16*y-8)
    q = (140-59*x*x-x)*step/80
    return (1-q)/y,q


def quad(f,l,r):
    return (r-l)*fsum(w*f(l+(r-l)*x) for x,w in NODES)


def orbit():
    raw = []
    a,eta = 1.,0.
    def lapse(y):
        return 1/(3*(1-y*y))
    def derivative(y):
        return early(y)[0]*lapse(y)
    for i in range(641):
        y = .25+i/2048
        if i:
            left = y-1/2048
            eta += quad(lambda z:lapse(z)*exp(-quad(derivative,left,z))/a,left,y)
            a *= exp(quad(derivative,left,y))
        H,q = early(y)
        raw.append((atanh(y)/3,y,a,H,eta,q))
    c = (1/YD**2-1)*a**6
    def density(x):
        return 1/sqrt(1+c*x**6)
    def inverse(y):
        return ((y**-2-1)/c)**(1/6)
    axis = [(1/a,inverse(5/8),96),(inverse(5/8),inverse(.75),96),
            (inverse(.75),.2,512),(.2,.008,128)]
    for lo,hi,n in axis:
        for j in range(n):
            x = lo+(hi-lo)*(j+1)/n if j<n-1 else hi
            eta += quad(density,x,lo+(hi-lo)*j/n)
            raw.append((asinh(x**-3/sqrt(c))/3,density(x),1/x,1/density(x),eta,0.))
    f = len(raw)-129
    d = raw[f][4]
    total = eta+quad(density,0,.008)
    for j,(t,y,a,H,eta,q) in enumerate(raw):
        r = .5+d-eta
        N = 2*(3*(1-y*y)-q)/y**2
        cs2 = 1/(1+3*cut(16*y-9))
        # N and D use the early field variable. The late canonical coefficient is 1.
        yield dict(i=j,t=t,y=y,a=a,H=H,eta=eta,remaining=total-eta,r=r,HR=a*r*H,
                   cs2=cs2,N=N,D=N/cs2,g=-2*q/y)


if __name__=='__main__':
    for k,v in proof().items():
        print(k,v.pretty())
    rows = list(orbit())
    for j in (0,256,512,640,736,832,1344,1472):
        print(j,*[round(rows[j][s],7) for s in ('t','a','H','eta','remaining','r','HR')])
    with (ROOT/'data/expansion.csv').open('w',newline='') as fp:
        writer = csv.DictWriter(fp,fieldnames=list(rows[0]),lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)
