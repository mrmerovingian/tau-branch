"""Independent homogeneous dynamics, interval endpoint and PDE checks."""
from decimal import Decimal,localcontext
from fractions import Fraction as F
from pathlib import Path
from math import exp, sqrt, isclose
import csv
import sys
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'analysis'))
import charge_bounds as cb


def read(name):
    with (ROOT/'data'/(name+'.csv')).open() as f:
        return [{k:float(v) if v else None for k,v in r.items()} for r in csv.DictReader(f)]


def check_intervals():
    with localcontext() as ctx:
        ctx.prec=60
        for j in range(-59,60):
            x=cb.box(F(j,20)).exp()
            y=(Decimal(j)/20).exp()*cb.S
            assert x.lo<=y<=x.hi
    for a in (F(-1,3),F(0),F(3,7),F(3,2)):
        for b in (F(1,10),F(5,9),F(9,5)):
            x,y=cb.box(a),cb.box(b)
            for v,r in ((x/y,a/b),(x*y,a*b),(x+y,a+b),(x-y,a-b)):
                assert v.lo<=r*cb.S<=v.hi
    cb.early_original()
    fine=cb.checked(4000,write=False)
    coarse=read('charge-bounds')
    for step,base in zip(fine,coarse,strict=True):
        for k in step:
            if not step[k]:continue
            if k.endswith('_lo'):assert step[k]>=base[k]-1e-12
            if k.endswith('_hi'):assert step[k]<=base[k]+1e-12
    bands=cb.band(4000,write=False)
    assert bands[0]['b0']==-.5 and bands[-1]['b1']==.02
    for a,b in zip(bands,bands[1:]):assert a['b1']==b['b0']


def homogeneous(R0,q,n):
    # Conformal time. Use A=log a, L=log(ax) with velocities defined
    # in harmonic time du=dt/x^2. These are not the PDE's w,s,Y variables.
    def rhs(z):
        A,L,f,B,D,p,tau=z
        v=exp(2*(A-L))
        pot=R0**2*(3+f*f)*exp(4*L-2*A)
        return (v*B,v*D,v*p,v*(pot-q*q*exp(2*A)),v*(2*pot-exp(2*L)),
                -2*R0*R0*exp(2*L)*f,exp(A))
    h=.9/n
    z=0.,0.,0.,-.5,-.48,sqrt(1.9608-6*R0**2-2*q*q),0.
    def move(z,r,f):return tuple(a+h*f*b for a,b in zip(z,r))
    for _ in range(n):
        a=rhs(z)
        b=rhs(move(z,a,.5))
        c=rhs(move(z,b,.5))
        d=rhs(move(z,c,1))
        z=tuple(s+h*(a1+2*b1+2*c1+d1)/6 for s,a1,b1,c1,d1 in zip(z,a,b,c,d))
    A,L,f,B,D,p,tau=z
    x=exp(L-A)
    return x,f*x,tau


def check_data():
    runs=read('charge')
    assert len(runs)==8
    plus=[r for r in runs if r['alpha']==.35 and r['q']==.01]
    assert [r['n'] for r in plus]==[960,1920,3840,7680]
    assert all(a['residual']>b['residual'] for a,b in zip(plus,plus[1:]))
    assert abs(plus[-1]['read']-plus[-2]['read'])<2.e-9 and plus[-1]['residual']<.00046
    minus=next(r for r in runs if r['alpha']<0)
    for key in ('radius','tau','residual','min_response','Y1'):assert minus[key]==plus[2][key]
    for key in ('read','late_phi2'):assert minus[key]==-plus[2][key]
    assert all(r['min_response']>.0083 and r['dw_max']<0 for r in runs if r['alpha'])
    zero=next(r for r in runs if r['alpha']==0)
    assert zero['read']==zero['late_phi2']==0
    radius=read('charge-constraints')[0]['r0']
    x,y,t=homogeneous(radius,.01,5000)
    for k,v in [('radius',x),('Y1',y),('tau',t)]:assert isclose(v,zero[k],abs_tol=2e-10)
    trace=read('charge-history')
    assert len(trace)==1353
    boxes=read('charge-bounds')
    for r in trace:
        if r['t']==0 or abs(100*r['t']-round(100*r['t']))>1e-8:continue
        b=boxes[round(100*r['t'])-1]
        for key,v in [('w',r['radius']**2),('tau',r['clock']),('g',r['mean_expansion']*r['radius']**2)]:
            assert b[key+'_lo']<v<b[key+'_hi']
    print('Independent harmonic ODE, 8 runs, 3 traces and refined characteristic bounds agree.')


if __name__=='__main__':
    check_intervals()
    check_data()
