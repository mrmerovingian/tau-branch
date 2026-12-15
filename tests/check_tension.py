"""Independent algebra, quadrature and convergence tests for Supplement 28."""
from pathlib import Path
from fractions import Fraction as Q
import csv
import json
from math import cos, exp, pi, sin, sqrt, tan
import mpmath as mp
import sympy as s

base = Path(__file__).resolve().parents[1]


def rows(name):
    with (base/'data'/('tension-'+name+'.csv')).open() as src:
        return [{k: float(v) for k,v in row.items()} for row in csv.DictReader(src)]


def near(x,y,tol=2e-11):
    assert abs(x-y) < tol, (x,y,tol)


def identities():
    x,d,l,c,g,t,k,z = s.symbols('x d l c g t k z',positive=True)
    b = d+(1-l)*x+l*x*x-l*x**3/3
    assert s.factor(s.diff(2*x*b.diff(x)-b,x) - (1-l*(1-x)**2+4*x*l*(1-x))) == 0
    ratio = s.sqrt(g/c)
    area = c*(ratio-z)+s.integrate(g/x**2,(x,ratio,1))
    cost = c*c*(ratio-z)+s.integrate(g**2/x**4,(x,ratio,1))
    assert s.simplify(area-2*s.sqrt(g*c)+g+c*z)==0
    assert s.simplify(cost-4*s.sqrt(g)*c**s.Rational(3,2)/3+c*c*z+g*g/3)==0
    # P14, P15 and growth exponent
    W = s.Symbol('W', positive=True)
    slope=s.sqrt(6)
    assert s.simplify(3*g-(slope*g-2*W/slope)**2/(2*g)-2*W+W**2/(3*g))==0
    eta,B = s.symbols('eta B',positive=True)
    f=(s.sqrt(z)-(2-eta)*s.sqrt(B))**2/(eta*(2-eta))
    assert s.simplify(B-z+f+2*z*f.diff(z)-(eta**2-1)*z*z*f.diff(z)**2/f-
                      2*(s.sqrt(z)-s.sqrt(B))**2/eta)==0
    # Friedmann and Klein-Gordon in the homogeneous segment (4)-(5).
    q,a,h=s.symbols('q a h', positive=True)
    C=(1-h*h)*(1+a*a)
    qp2=(1-q*q)*(q*q+h*h*a*a)/(q*q+a*a)
    b=q*q+qp2
    fp2=2*C*a*a/(q*q+a*a)**2
    v=C*q*q*(3*q*q+2*a*a)/(q*q+a*a)**2
    assert s.factor(3*b-3*h*h-q*q*fp2/2-v)==0
    assert s.factor(q*q*fp2.diff(q)/2-2*q*fp2+v.diff(q))==0
    assert s.factor(b.diff(q)*q/2-fp2*q*q/2)==0
    # Characteristic constraints (P6)-(P8).
    v=s.symbols('v')
    K,J,U=[s.Function(i)(v) for i in ('K','J','U')]
    r=s.exp(-v)
    e=s.exp(-v-K)
    ru=-s.exp(K)*(d-J)*e/(4*r*r)
    assert s.simplify(r.diff(v,2)-e.diff(v)*r.diff(v)/e+r*K.diff(v))==0
    assert s.simplify((r*ru).diff(v).subs(J.diff(v),s.exp(-K)*(r**3*U-r))
                      -e*(r**2*U-1)/4)==0


def controls():
    # Elementary strict margins. pi is bracketed by the classical rational bounds.
    pmin,pmax=Q(333,106),Q(355,113)
    assert pmin/2-Q('.676') > Q('.885')
    assert pmax/2-Q('.766') < Q('.80935')
    assert Q('.95065')+2*Q('1.01')*Q('1.021') < Q('3.05')
    assert Q('.882')-Q('.075')-pmax/4*(1+Q(1,4000)**2)>Q('.021')
    assert Q('.8825')-Q('.075')-pmin/4<Q('.023')
    # sin lower Taylor polynomial, cos lower estimate.
    x=Q('.8815')
    sn=x-x**3/6+x**5/120-x**7/5040
    delta=Q('.075')
    correction=Q('2.2')*delta*Q('.005')/(1-Q('1.1')*delta**2)
    assert correction < Q('.000831') and sn>Q('.771')
    assert (1-Q('.023')**2/2)*(sn-correction)>Q('.76')
    coslower=1-Q('.796')**2/2+Q('.796')**4/24-Q('.796')**6/720
    assert coslower*coslower*Q('2.2')>1
    # Ring Kottler layer and (7)
    assert .885+2*1.01*1.021 < 2.95
    assert sin(3.05)/.708>.129 and sin(3.05)/.699<.132
    assert .129**3*(.92-.05**2)/2>.0009
    assert .132**3*1.1/2<.0013 and .002*.14**2*4/2<.00008
    assert .75<sin(.882)-2.2*.01*.011
    assert 2.85*.13/1.87>.15


def mass():
    values=rows('mass')
    assert len(values)==222
    mp.mp.dps=36
    r=66-6*mp.sqrt(115)
    a,l=2/r,r*r/72
    b=lambda x:a-x+l*x**3/3
    star=mp.findroot(lambda x:2*(1-x)*(1-l*x*x)-b(x), .77)
    jstar=b(star)**2/(1-star)
    near(jstar,.85183120029,1e-10)
    previous=1e100
    for i,row in enumerate(values):
        mu,z,c,u,j,low,high,local=row.values()
        near(local,jstar)
        near(high,2*(1-l*star**2))
        near(2*mp.sqrt(2*low)-low,a)
        assert j<=previous+1e-11 and j>=jstar-1e-11 and 0<=z<u<=1+1e-12
        previous=j
        if mu>=high:
            near(j,local)
        if z>0:
            near(c,2*(1-l*z*z))
        if i%11==0 or mu in (.1,1,low,high,2.2):
            G=min(mu,high)
            def f(x): return c if x<=u else G/x**2
            near(mp.quad(f,[z,u,1]),b(z))
            near(mp.quad(lambda x:f(x)**2,[z,u,1]),j)
            for k in range(1,101):
                y=z+(1-z)*k/100
                area=(c*(u-y)+G*(1/u-1)) if y<u else G*(1/y-1)
                assert b(y)>area
    near(next(v for v in values if v['mu']==1)['J_inf'],.963665307135,1e-10)


def curves():
    series=rows('signal')
    traces=rows('trace')
    data=json.loads((base/'assets/tension-data.js').read_text().split('=',1)[1].strip()[:-1])
    assert len(series)==8 and len(traces)==502
    b=mp.mpf(1)/20
    a=b*b/10
    f=lambda q:mp.sqrt((q*q+a*a)/(q*q+b*b*a*a)/(1-q*q))
    i=mp.quad(f,[mp.sqrt(.5),1])
    j=mp.quad(f,[0,a*b,a,mp.sqrt(.5)])
    for ix,xi in enumerate([.075,.01]):
        model=data[ix]
        curves=[r for r in traces if r['xi_start']==xi]
        rs=[r for r in series if r['xi_start']==xi]
        assert [r['n'] for r in rs]==[50,100,200,400]
        vals=[r['gain'] for r in rs]
        diffs=[abs(y-x) for x,y in zip(vals,vals[1:])]
        assert diffs[0]>diffs[1]>diffs[2] and diffs[-1]<3e-10
        end=rs[-1]
        near(i,end['I'])
        near(j,end['J0'])
        near(i+xi,model['bounce'])
        near(end['eta_read'],.882-i-xi)
        near(end['gain'],model['gain'],1e-10)
        # Independently invert time by integration in the angular variable.
        eta=mp.quad(lambda t:mp.sqrt((mp.cos(t)**2+a*a)/(mp.cos(t)**2+b*b*a*a)),
                    [0,mp.acos(end['q_read'])])
        near(eta,end['eta_read'],1e-10)
        near(end['free'],sin(.882)*end['q_read']/end['q_start']**2)
        assert 0 < end['loss'] < .000831/end['q_start']**2
        assert end['gain']>.76/end['q_start']**2 and end['H_read']>0
        assert len(curves)==len(model['trace'])==251 and len(model['path'])==883
        for k,(r,y) in enumerate(zip(curves,model['trace'])):
            near(r['gain'],y,6e-11)
            if k and k<250:
                assert curves[k-1]['proper_time']<r['proper_time']
            if abs(r['proper_time']-end['tau_read'])<=.0005:
                assert y>.76/end['q_start']**2
        near(model['trace'][120],model['gain'],3e-10)
        path=model['path']
        assert (path[0][2]>0)==(ix==0)
        assert path[65 if ix==0 else 0][2]<0
        assert path[-1][1]>0
        assert sum((p[2]>0)!=(n[2]>0) for p,n in zip(path,path[1:]))==2-ix
        for q,z,plus,minus in path:
            assert minus<0 and q>0 and q<=1
            if z>0:
                near(q*q*tan(z)**2,(1-q*q)*(q*q+a*a*b*b)/(q*q+a*a),3e-10)



def narrow():
    # Exact Taylor upper bound for delta sqrt(C) sinh(sqrt(C) T).
    delta, C, T = Q('.005'), Q(17), Q('.8825')
    term=delta*C*T
    partial=term
    for i in range(1,15):
        term*=C*T*T/((2*i)*(2*i+1))
        partial+=term
    ratio=C*T*T/(30*31)
    upper=partial+term*ratio/(1-ratio)
    assert upper < Q('.392')
    assert Q('.99')*(Q('.771')-upper)>Q('.36')
    assert Q('.99')*(Q('.77')-Q('.1'))>Q('.65')
    assert 6/Q('.65')**2+Q('.85')*Q('2.2')<C
    u=Q('.075')*Q('1.1')
    assert (1-u+u*u/2-u**3/6)**2 > 2*Q('.65')**2
    # Identity N1 on an arbitrary smooth radial background away from r=0.
    t,x,m=s.symbols('t x m')
    r,b,u=(s.Function(y)(t,x) for y in ('r','b','u'))
    Y=r*u
    P=b*b*m+(r.diff(x,2)-r.diff(t,2))/r
    kg=(r*r*u.diff(t)).diff(t)-(r*r*u.diff(x)).diff(x)+b*b*r*r*m*u
    assert s.simplify(r*(Y.diff(t,2)-Y.diff(x,2)+P*Y)-kg)==0
    # P11 from the stationarity equation. K'=|f'|^2/2.
    y=s.exp(-t)
    f,K,V,Z=[s.Function(i)(t) for i in ('f','K','V','Z')]
    zp=s.exp(-K)*(y-y**3*V)
    expr=zp.diff(t)+(3-K.diff(t))*zp-K.diff(t,2)*Z-2*y*s.exp(-K)
    expr=expr.subs(V.diff(t),-s.exp(K)/y**3*(zp*f.diff(t)+Z*f.diff(t,2))*f.diff(t))
    assert s.simplify(expr.subs(K.diff(t,2),f.diff(t)*f.diff(t,2)).subs(K.diff(t),f.diff(t)**2/2))==0

if __name__=='__main__':
    for test in [identities,controls,mass,curves,narrow]:
        test()
        print('OK',test.__name__)
