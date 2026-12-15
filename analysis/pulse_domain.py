"""A finite scalar plateau and its domain of dependence in the 0.37 action.

Sample the smooth homogeneous continuation, including the short elliptic end.
The CSV is for plotting. The separate test certifies the bounds by intervals.
"""
import csv
from math import cos, exp, hypot, sin, sqrt
from pathlib import Path

if __package__:
    from . import parent, shear
else:
    import parent
    import shear


FILE = Path(__file__).resolve().parents[1]/'data'/'pulse-domain.csv'
COLUMNS = 'eta xi left right light guard cs2 H D N chi R minus plus tau'.split()
XI = 1.18-3/(32*512)
U = .001


def speeds(y,state):
    h,accel,d,c,*_ = shear.flow(y,state,True)
    r,_,delta,_,q,_,_,u = state
    rate = 1/(r*(1+delta))
    light = r*exp(-q)*rate
    guard = light*sqrt(1+(c-1+hypot(c-1,.001))/2)+.003
    return light,guard,rate*u,rate


def rhs(y,state):
    return shear.flow(y,state[:8])+speeds(y,state[:8])


def samples(n=128000):
    assert n%128000 == 0
    state = shear.start(n,0,U)+(0.,0.,0.,0.)
    for i in range(-n//5,n*483//2000+1):
        y = i/n
        step = n//(1000 if y<=.23 else 8000 if y<=.239 else 128000)
        if i%step == 0:
            h,_,d,c,*_ = shear.flow(y,state[:8],True)
            l,g,chi,tau = state[8:]
            xi = XI-l
            radius = exp(state[4])*sin(xi)/state[0]
            yield (y,xi,.28+g,1.19-g,*speeds(y,state[:8])[:2],c,h,d,d*c,
                   chi,radius,h*radius-cos(xi),h*radius+cos(xi),tau)
        if i<n*483//2000:
            state = parent.advance(rhs,y,state,1/n)


def main():
    rows = list(samples())
    with FILE.open('w',newline='') as stream:
        writer = csv.writer(stream,lineterminator='\n')
        writer.writerow(COLUMNS)
        writer.writerows(rows)
    print(len(rows),'samples')
    print('last positive and first negative samples')
    j = next(i for i,row in enumerate(rows) if row[9]<0)
    for row in rows[j-1:j+1]:
        print(dict(zip(COLUMNS,row)))


if __name__ == '__main__':
    main()
