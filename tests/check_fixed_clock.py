"""Independent proper-time clock check using moving-boundary kinematics and quadrature."""
import csv
from math import sqrt, hypot, sinh
from pathlib import Path
import sys
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'analysis'))
from branch import STATION,ENERGY,potential,time
from autonomy import integral,root


def receive(k,l,tau,n):
    # Difference of Schwarzschild times in the regular static patch.
    def f(r):return potential(r,k,l)
    def speed(r,e):return sqrt(1-f(r)/e**2)
    def delay(r):
        def difference(s):
            a=r+s
            return (1/speed(a,1)-1/speed(a,ENERGY))/f(a)
        return sqrt(f(STATION))*integral(difference,STATION-r,32)
    r=root(lambda a:delay(a)-tau,2.14,STATION)
    v=speed(r,1)
    u=speed(r,ENERGY)
    speed_in_dust=(u-v)/(1-u*v)
    p=r*speed_in_dust/sqrt(1-speed_in_dust**2)
    def A(t):
        return (1+(k+2*l)/l*sinh(1.5*sqrt(l)*t)**2)**(1/3)
    def travel(t):
        return integral(lambda s:p/(A(s)*hypot(A(s),p)),t,n)
    rem=1-travel(time(r,k,l))
    t=root(lambda x:travel(x)-rem,3,4.5)
    return dict(launch=tau,entry=r,momentum=p,proper=t,arrival=integral(lambda s:1/A(s),t,n))


def check():
    def bounds(name):
        with (ROOT/'data'/name).open() as stream:
            return {row['quantity']:(float(row['lower']),float(row['upper']))
                    for row in csv.DictReader(stream)}
    box=bounds('branch-bounds.csv')
    d=bounds('fixed-clock.csv')
    assert len(d)==14
    assert box['box_future'][1]-1<d['bit0_arrival'][0] and d['bit1_arrival'][1]<1+box['box_eta_h'][0]
    assert d['bit0_proper'][1]+.025<3.715<d['bit1_proper'][0]-.025
    assert d['bit0_arrival'][1]+.005<1.715<d['bit1_arrival'][0]-.005
    for b in range(2):
        prefix=f'bit{b}_'
        assert d[prefix+'distance_before'][1]<1<d[prefix+'distance_after'][0]
        for k in (1.8077,1.8078,1.8079):
            for l in (.05316,.05317,.05318):
                for launch in d[prefix+'launch']:
                    r=receive(k,l,launch,128)
                    for key,x in r.items():
                        lo,hi=d[prefix+key]
                        assert lo<=x<=hi,(key,x,lo,hi)
                    assert abs(r['proper']-receive(k,l,launch,256)['proper'])<1e-8
    print('OK — fixed clocks, exterior time difference, local velocity boost, 36 corner and interior runs')


if __name__=='__main__':
    check()
