"""Independent quadrature of mass transport without the integration-by-parts identity."""
from pathlib import Path
from decimal import Decimal as D
import csv
import sys
from math import pi,sin,cos,exp

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'analysis'))
from sky_tail import records


def independent(end,sign,amp,n=30000):
    start=-.15
    T=end-start
    h=T/n
    infinity=end==pi/2
    def f(x):
        return exp(1-1/(1-x*x)) if abs(x)<1 else 0.
    mass=z=ans=0
    for i in range(n):
        x=h*(i+.5)
        y=2*x-T
        a=1/cos(end-x)
        r=1 if infinity else a*sin(x)
        rp=0 if infinity else a*a*cos(end)
        dz=-sin(y)/cos(start)**2*(sign*f((abs(y)-1.3)/.08)+amp*f((abs(y)-.91)/.07))
        z+=h*dz/2
        dm=cos(2*x-end)/4*(dz-z*rp/r)**2+rp*z*z/2
        mass+=h*dm/2
        ans+=h*a*a*(z*z/r**2-2*mass/r**3)*z
        mass+=h*dm/2
        z+=h*dz/2
    assert abs(z)<1e-12
    return (ans if infinity else ans*cos(end)),mass


def check():
    with (ROOT/'data/sky-tail.csv').open() as f:
        saved=list(csv.DictReader(f))
    assert len(saved)==14
    assert saved==[{k:str(v) for k,v in r.items()} for r in records()]
    values={(r['target'],r['term']):(D(r['lower']),D(r['upper'])) for r in saved}
    for sign in (1,-1):
        for noise in (-.6,0,.6):
            states=[]
            for name,end in [('finite',1.25),('boundary',pi/2)]:
                y,m=independent(end,sign,noise)
                states.append(m)
                lo,hi=values[name,'uniform']
                assert lo<-sign*y<hi
                if noise==.6:
                    lo,hi=values[name,'plus' if sign==1 else 'minus']
                    assert lo<y<hi
                if noise==0:
                    lo,hi=values[name,'c0']
                    assert lo<sign*y<hi
            assert abs(states[0]-states[1])<1e-9
    assert values['boundary','uniform'][0]>D('.0008')
    assert values['finite','uniform'][0]>D('.00314')
    with (ROOT/'data/sky-late.csv').open() as f:
        rows=[{k:float(v) for k,v in row.items()} for row in csv.DictReader(f)]
    assert len(rows)==10
    for bit in range(2):
        res={(r['n'],r['epsilon']):r['coefficient'] for r in rows if r['bit']==bit}
        exact,_=independent(1.25,1-2*bit,.6)
        assert res[2560,.08]*exact<0
        assert res[5120,.08]*exact>0
        assert abs(res[10240,.08]-exact)<abs(res[5120,.08]-exact)/5
        for eps in (.02,.04,.08):
            assert abs(res[10240,eps]/exact-1)<.03
    print('Cubic tail: certified enclosures, two independent characteristic integrals, both signs and three grids.')


if __name__=='__main__':check()
