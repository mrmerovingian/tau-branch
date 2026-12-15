"""Algebra and independent RK4 shooting using the endpoint parameters in bending.csv."""
import csv
import json
import math
from pathlib import Path
import sys
import numpy as np
import sympy as s

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'analysis'))
from bending import A0, EPS, R0, HEADER, ingredients, series


def identities():
    G, U, R, H, Pi, X, t = s.symbols('Gamma U r H Pi X t',positive=True)
    m = R*(1-G**2+U**2)/2
    D = (Pi**2+X**2)/2
    deriv = {G:m/R**2+H*U-R*D/2, U:H*G-R*Pi*X/2, R:G}
    diff = lambda expr: sum(s.diff(expr,k)*v for k,v in deriv.items())
    assert s.simplify(diff(m)-R**2*(G*D-U*Pi*X)/2)==0
    f = s.sqrt(G**2-(1-t**2)*U**2)
    for sign in (-1,1):
        w = f + sign*t*U
        formula = G*m/(f*R**2)+sign*t*w*H*G/f-R*(G*D-(1-t*t)*U*Pi*X)/(2*f)-sign*t*R*Pi*X/2
        assert s.simplify(diff(w)-formula)==0
    v = s.symbols('v',real=True)
    assert s.simplify(s.diff(v/s.sqrt(1-v**2),v)-(1-v**2)**(-s.Rational(3,2)))==0
    # Independent check of all order transitions, including growing energy.
    for log_E in range(-24,25):
        for log_K in range(-4,25):
            for log_N in range(0,25):
                t0=min(log_K,log_N,(log_K+log_E)/2)
                q=min(log_K,log_N,(log_N+log_E)/2,(log_K+3*log_E)/4)
                assert q==min(t0,(t0+log_E)/2)


def shoot(n,lam,dp,dm,steps):
    # No Picard iteration, no rebalancing or endpoint projection.
    v,L,J,base,up,down=ingredients(n,lam,2*steps)
    rhs_table = np.stack([v,L,J,base+dp*up+dm*down],axis=1).tolist()
    def rhs(i,x):
        v,l,j,F2 = rhs_table[i]
        a,b,dr,T,e = x
        r = R0+dr/n**2
        om = math.exp(-T)
        C = (om**2-a*b/n**2)/(2*r)
        return np.array([EPS*(l*a+j*C-F2/(r*l)), EPS*(-j*b+l*C-F2/(r*j)),
                         .5*EPS*(l*a+j*b),EPS*v,F2/(om*math.sqrt(l*j))])
    x=np.array([A0,A0,0,0,0])
    for i in range(0,2*steps,2):
        k1=rhs(i,x)
        k2=rhs(i+1,x+k1/(2*steps))
        k3=rhs(i+1,x+k2/(2*steps))
        k4=rhs(i+2,x+k3/steps)
        x+=(k1+2*k2+2*k3+k4)/(6*steps)
    return x


def check():
    with (ROOT/'data/bending.csv').open() as f:
        reader=csv.reader(f)
        assert next(reader)==HEADER
        tab=np.array(list(reader),float)
    assert tab.shape==(21,19)
    js=(ROOT/'assets/bending-data.js').read_text().strip()
    vals,paths=json.loads(js.split('=',1)[1][:-1])
    np.testing.assert_allclose(vals,tab,rtol=1e-10,atol=1e-15)
    low,mid,high=[list(series(s)) for s in (4000,8000,16000)]
    for mat in (low,mid,high):
        a=np.asarray([r for r,_ in mat])
        assert np.min(a[:,8:10])>A0/2 and np.min(a[:,5:7])>.25
        assert np.max(a[:,13])<7 and np.min(a[:,14:16])>0
        assert np.all((a[:,16]>8000)&(a[:,16]<8500))
        assert np.all((a[:,17]>2)&(a[:,17]<4))
        assert np.all((a[:,18]>.99)&(a[:,18]<1.1))
        d=np.max(abs(a-tab),axis=0)
        print(int(a[0,3]),'max differences vs CSV',d[[5,6,11,12,13,16]])
        assert d[5:7].max()<5e-6 and d[11:13].max()<1e-6
    err=[]
    for i,(row,trace) in enumerate(mid):
        np.testing.assert_allclose(tab[i],row,rtol=1e-10,atol=2e-14)
        np.testing.assert_allclose(paths[i],trace[:,::20],rtol=1e-12,atol=6e-9)
        a,b,dr,T,e=shoot(row[1],row[2],row[5],row[6],6000)
        err.append([abs(a-A0),abs(b-A0),abs(dr-row[10]),abs(T),abs(e-row[11])])
    print('Independent RK4 max differences',np.max(err,axis=0))
    assert np.max(err)<1e-8


if __name__=='__main__':
    identities()
    check()
    print('Identities, 35525 scale triples, 63 initial cells and 21 RK4 checks passed.')
