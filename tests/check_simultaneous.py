"""Independent checks for the simultaneous-limit manuscript (not a formal PDE proof)."""
import csv
from fractions import Fraction as F
import json
from pathlib import Path
import random

import mpmath as mp
import sympy as sp

ROOT = Path(__file__).resolve().parents[1]


def symbolic():
    x,k,b,t,u,r,L,p,w,A,D,R,h = sp.symbols('x k beta t u r Lambda p W A D R h',positive=True)
    eps = 3*k+b*k**2
    y = 1+k*x
    rhs = (b+(6+3*b*k)*x+(-3+9*k+3*b*k*k)*x*x+
           (-k+3*k*k+b*k**3)*x**3)/(3*y)
    assert sp.cancel((1-k-2/(3*y)-(1-eps)*y*y/3)/k**2-rhs)==0
    assert sp.cancel(rhs.subs(k,0)-(1+b/3-(x-1)**2))==0
    assert sp.cancel(eps.subs(b,t-3+k)-(1-(1-k)**3)-t*k**2)==0
    e = u**2*(3-u)/(1-u)**3
    assert sp.cancel(1-(1-e)*(1-u)**2-2*u/(1-u))==0
    assert sp.limit(2*u/sp.sqrt(e),u,0,dir='+')==2/sp.sqrt(3)
    # Integrating factor on a normal outgoing ray, section 4.
    c = 1-L*r**2
    A_dot = D*c*A/(2*r)-w**2/D
    assert sp.cancel(-A_dot/(A+h*h)+D*c*A/(2*r*(A+h*h))-w**2/(D*(A+h*h)))==0
    weight=1/r-2*p/r**2+2*p*p/r**3
    assert sp.cancel(weight.diff(r)/(2*r)+((r-2*p)**2+2*p*p)/(2*r**5))==0
    H=sp.symbols('H',positive=True)
    C=h*(H-2*h)/(1-h)
    a=1-p**2-C
    U=1-p**2+H-h
    Ri=p**2+x+h*(U-x)
    for z,target in [(a,1+h**2),(a+h,1+h),(U,1+H-h)]:
        assert sp.cancel(Ri.subs(x,z)-target)==0
    # Check the scale conditions used for closing the two estimates.
    for a in [F(1,8),F(1,4)]:
        assert -F(1,2)-a < -2*a and -1 < -a and -2 + 3*a < -1
    a=F(1,8)
    # Weighted local comparison in section 9.2 and geodesic tolerances in 9.3.
    error=-2+7*a
    assert 2-7*a > 0 and 1+error<0 and 2+error+a==1
    assert -4+8*a < -3+6*a < -3+7*a
    assert -1 < -4*a and -1+3*a < -a
    assert -F(3,2)+4*a < -a and -2+3*a < -5*a


def windows():
    mp.mp.dps=60
    with (ROOT/'data/simultaneous.csv').open(encoding='utf8') as f:
        table=list(csv.DictReader(f))
    text=(ROOT/'assets/simultaneous-data.js').read_text().strip()
    js=json.loads(text.split('=',1)[1][:-1])
    assert len(table)==len(js)==2505
    for i,(item,entry) in enumerate(zip(table,js)):
        p,st=2+i//501,i%501-100
        assert p==entry['power']==int(item['power'])
        assert st==entry['step']==int(item['step'])
        k=mp.mpf(10)**(-p)
        b=mp.mpf(st)/100-3+k
        e=3*k+b*k**2
        check=1-(1-e)**(mp.mpf(1)/3)-k
        if st==0:
            assert abs(check)<mp.mpf('1.e-55')
        else:
            assert (check>0)==(st>0)
        assert entry['open']==(st>0)==(item['open']=='True')
        for key,expected in [('beta',b), ('epsilon',e), ('center',((1-e)**(-mp.mpf(1)/3)-1)/k),
                             ('cap',(1/mp.sqrt(1-e)-1)/k)]:
            assert abs(entry[key]-expected)<mp.mpf('1e-15')
            assert float(item[key])==entry[key]
        if st<=0:
            assert not item['left'] and not item['right'] and entry['width']==0
            continue
        # Solve the depressed cubic analytically, at higher precision.
        angle=mp.asin(mp.sqrt((1-e)/(1-k)**3))/3
        scale=2*mp.sqrt((1-k)/(1-e))
        a=(scale*mp.sin(angle)-1)/k
        b=(scale*mp.sin(mp.pi/3-angle)-1)/k
        cap=(1/mp.sqrt(1-e)-1)/k
        assert a < entry['center'] < min(b,cap)
        assert entry['included']==(b<cap)==(item['included']=='True')
        for key,expected in [('left',a),('right',min(b,cap)),('width',min(b,cap)-a)]:
            assert abs(entry[key]-expected)<mp.mpf('1e-15')
            assert float(item[key])==entry[key]


def blocks():
    # Rational witnesses for (23), including a zero slope and very small optical cost.
    rng=random.Random(137)
    for _ in range(4000):
        ell=F(rng.randint(1,200),300)
        s=F(rng.randint(0,7),7)
        error=F(rng.randint(1,30),300)
        theta=min(ell,(s*ell+error)*F(rng.randint(0,100),100))
        psi=s*ell+error-theta
        c=F(1,10**rng.randint(0,18))
        m2=F(rng.randint(1,12),4)
        osc=F(rng.randint(1,40),30)
        L2=min(theta*psi/m2,2*(ell-theta)*osc/c)
        scale=ell*s/(ell*s+error)
        a=scale*theta/ell
        z2=m2*L2*(scale/ell)**2
        assert 0<=a<=s and z2<=a*(s-a)
        assert z2 <= 1-a and ell*c*z2<=2*m2*(1-a)*osc
        assert 4*(1-scale)**2*m2*L2<=error**2

if __name__ == '__main__':
    symbolic()
    windows()
    blocks()
    print("Simultaneous limit: symbolic identities, 2505 windows and 4000 rational blocks passed.")
