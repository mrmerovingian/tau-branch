"""Outer radiation pulse, escaping null rays and a protected metric event horizon.
Units L=20m. The certificate uses integer intervals; the plot uses RK4.
"""
import csv
from pathlib import Path
if __package__:
    from .expansion import cut, cut_edge
    from .quantum import ONE,S,Box
else:
    from expansion import cut, cut_edge
    from quantum import ONE,S,Box

DATA = Path(__file__).resolve().parents[1]/'data'
A = .1
START = 5.
END = 5.5


def mass(v,b):
    return A+(b-A)*(1-cut(2*(v-START)))


def step(v,x,h,b):
    def f(s,u):
        return (1-mass(s,b)/u)*.5
    p = h*f(v,x)
    q = h*f(v+h/2,x+p/2)
    r = h*f(v+h/2,x+q/2)
    w = h*f(v+h,x+r)
    return x+(p+2*q+2*r+w)/6


def trajectory(b,n=400):
    # v from one through the end of the pulse; n cells per unit.
    assert n%2==0
    count = 9*n//2
    path = [(1.,1.)]
    for i in range(count):
        v,x = path[-1]
        path.append((1.+(i+1)/n,step(v,x,1/n,b)))
    return path


def horizon(b,n=400):
    # Only called if the last ray from the inner boundary stays inside.
    r = b
    path = [(END,r)]
    for i in range(9*n//2):
        v = END-i/n
        x = step(v,r,-1/n,b)
        if x>=v-1/n:
            left,right = v-1/n,v
            for _ in range(48):
                mid = (left+right)/2
                if step(v,r,mid-v,b)>mid:
                    left=mid
                else:
                    right=mid
            path.append((right,right))
            return path[::-1]
        r = x
        path.append((v-1/n,x))
    raise ValueError('No certified exterior horizon on the initial surface')


def r5():
    # 2(x-1)+0.2 ln((x-.1)/.9)=4
    lo,hi = 2*S,3*S
    while hi-lo>10**10:
        m = (hi+lo)//2
        x = Box(m,m)
        value = x-ONE/10-9*(10*(3-x)).exp()/10
        if value.lo>0:
            hi=m
        elif value.hi<0:
            lo=m
        else:
            break
    return Box(lo,hi)


def transfer(b,backward=False,n=8192):
    assert 5*S//2<=b.lo<=b.hi<=48*S//10
    y = b if backward else r5()
    prev = ONE if backward else 0*ONE
    h = ONE/(2*n)
    for j in range(1,n+1):
        k = n-j if backward else j
        assert k*S%n==0
        next_value = 1-cut_edge(k*S//n)
        blend = Box(min(prev.lo,next_value.lo),max(prev.hi,next_value.hi))
        mu = ONE/10+(b-ONE/10)*blend
        cell = Box(y.lo-h.hi,y.hi+h.hi)
        assert cell.lo>2*S
        speed = (1-mu/cell)/2
        assert -S<speed.lo<=speed.hi<S
        y += (-h if backward else h)*speed
        prev = next_value
    return y


def initial_test(x,y):
    # y is x_h(5); test the sign of x+5-2y+.2 log((x-.1)/(y-.1)).
    return x-ONE/10-(y-ONE/10)*(10*y-5*x-25).exp()


def proof():
    # Outward bounds at prespecified rational endpoints. No plot values enter the proof.
    left = 30074*ONE/10000
    right = 30075*ONE/10000
    g1,g2 = transfer(left)-left,transfer(right)-right
    assert g1.lo>0>g2.hi
    c = transfer(4*ONE)
    assert 29648*S//10000<c.lo<=c.hi<29651*S//10000
    y = transfer(4*ONE,True)
    assert initial_test(28222*ONE/10000,y).hi<0<initial_test(28224*ONE/10000,y).lo
    return dict(x5=r5(),gap_left=g1,gap_right=g2,ray=c,h5=y)


def summary(b):
    path = trajectory(b)
    end = path[-1][1]
    hit = horizon(b)[0][0] if end<b else ''
    return b,round(b/A,4),end,end-b,hit


def save():
    records = [summary(j/20) for j in range(50,97)]
    selected = [3.,3.1,3.5,4.,4.5]
    rays = []
    for b in selected:
        for name,table in [('boundary',trajectory(b,100)),('horizon',horizon(b,100) if summary(b)[-1] else [])]:
            for v,x in table:
                rays.append((b,name,v,x,mass(v,b)))
    for name,header,rows in [('exterior','B ratio outgoing gap horizon',records),
                             ('exterior-rays','B kind v r mu',rays)]:
        with (DATA/(name+'.csv')).open('w',newline='') as f:
            w = csv.writer(f,lineterminator='\n')
            w.writerow(header.split())
            w.writerows(rows)
    print(len(records),len(rays))


if __name__=='__main__':
    for k,x in proof().items():
        print(k,x.pretty())
    save()
