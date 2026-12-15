"""Sharp collinearity test for the Steward optical polarimetry of 3C 273.
All inputs to the strip certificates are scaled integers. No angular grid is used.
"""
import csv
from collections import namedtuple
from decimal import Decimal
from fractions import Fraction as Q
from math import fsum, hypot, sqrt
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
K = 10**16                       # one percentage point
Point = namedtuple('Point','idx cycle date x y sig')
Vector = namedtuple('Vector','x y z i j')


def fixed(a):
    assert int(a*K)==a*K
    return int(a*K)


def read():
    with (ROOT/'data/stokes-observed.csv').open() as stream:
        spec = [r for r in csv.DictReader(stream) if r['band']=='5000-7000']
    return [Point(i,int(r['cycle']),r['date'],fixed(100*Decimal(r['q'])),
                  fixed(100*Decimal(r['u'])),fixed(Decimal(r['p_err_pct'])))
            for i,r in enumerate(spec)]


def hull(vertices):
    def turn(a,b,c):
        return (a.x*(b.y*c.z-b.z*c.y) - a.y*(b.x*c.z-b.z*c.x)
                +a.z*(b.x*c.y-b.y*c.x))
    def side(vs):
        chain=[]
        for p in vs:
            while len(chain)>1 and turn(chain[-2],chain[-1],p)<=0:
                chain.pop()
            chain.append(p)
        return chain[:-1]
    unique = {(Q(v.x,v.z),Q(v.y,v.z)):v for v in vertices}
    ordered=[unique[k] for k in sorted(unique)]
    return side(ordered)+side(reversed(ordered))


def sharp(points,mode):
    # Each pair supplies two opposite support vectors. The current polygon
    # gives a lower bound. A separating pair improves it until also feasible.
    def weight(p):
        return p.sig if mode=='scaled' else K
    def vectors(a,b):
        return [Vector(i.x-j.x,i.y-j.y,weight(i)+weight(j),i.idx,j.idx)
                for i,j in ((a,b),(b,a))]
    poly=hull(vectors(points[0],points[1])+vectors(points[0],points[2]))
    assert len(poly)>=4
    def edge(v,w):
        a=v.y*w.z-v.z*w.y
        b=v.z*w.x-v.x*w.z
        c=v.x*w.y-v.y*w.x
        assert c>0
        return Q(c*c,a*a+b*b),a,b,c
    while True:
        r2,a,b,c=min(edge(v,w) for v,w in zip(poly,poly[1:]+poly[:1]))
        lo,i = max((a*p.x+b*p.y-weight(p)*c,p) for p in points)
        hi,j = min((a*p.x+b*p.y+weight(p)*c,p) for p in points)
        if lo<=hi:
            break
        poly=hull(poly+vectors(i,j))
    assert lo==hi
    norm=hypot(a,b)
    return dict(radius=sqrt(float(r2)),nx=a/norm,ny=b/norm,offset=lo/(K*norm),
                pairs=' '.join(str(v.i)+'/'+str(v.j) for v in poly),
                a=a,b=b,c=c,h=lo)


def statistic(points):
    # Minimum weighted error across all affine lines, nominal noise only.
    weights=[(K/p.sig)**2 for p in points]
    mean=lambda xs:fsum(w*v for w,v in zip(weights,xs))/fsum(weights)
    x0=mean(p.x/K for p in points)
    y0=mean(p.y/K for p in points)
    x=[(p.x/K-x0)*K/p.sig for p in points]
    y=[(p.y/K-y0)*K/p.sig for p in points]
    dot=lambda x,y:fsum(a*b for a,b in zip(x,y))
    a,b,c=dot(x,x),dot(x,y),dot(y,y)
    return (a+c-hypot(a-c,2*b))/2


def groups(points):
    yield 'all',points
    for i in range(1,11):
        yield 'cycle'+str(i),[p for p in points if p.cycle==i]
    for i in range(1,11):
        yield 'omit'+str(i),[p for p in points if p.cycle!=i]
    yield 'late',[p for p in points if p.cycle>2]
    yield 'precise',[p for p in points if p.sig<=K//20]
    seen=set()
    first=[]
    for p in points:
        if p.date not in seen:
            first.append(p)
            seen.add(p.date)
    yield 'daily',first
    yield 'march',[p for p in points if '2010-03-15'<=p.date<='2010-03-21']
    yield 'quiet',[p for p in points if p.x**2+p.y**2<=(K//2)**2 and p.sig<=K//20]


def main():
    pts=read()
    assert len(pts)==389
    rows=[]
    for name,group in groups(pts):
        for mode in ('uniform','scaled'):
            result=sharp(group,mode)
            rows.append(dict(sample=name,mode=mode,n=len(group),residual=statistic(group),**result))
        print(name,len(group),*(round(r['radius'],6) for r in rows[-2:]),round(rows[-1]['residual'],2))
    with (ROOT/'data/stokes.csv').open('w',newline='') as stream:
        w=csv.DictWriter(stream,fieldnames=rows[0],lineterminator='\n')
        w.writeheader()
        w.writerows(rows)


if __name__=='__main__':
    main()
