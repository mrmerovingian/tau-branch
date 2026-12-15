"""Independent identities, interval margins and data regressions for Supplement 29."""
from pathlib import Path
from fractions import Fraction as F
from math import sin,cos,tan,pi,sqrt
import csv
import json
import sympy as s
import mpmath as mp

base=Path(__file__).resolve().parents[1]
def rows(name):
    with (base/'data'/('neck-'+name+'.csv')).open() as fp:
        return [{k:float(v) for k,v in line.items()} for line in csv.DictReader(fp)]


def near(x,y,tol=1e-10):
    assert abs(x-y)<tol,(x,y,tol)


def algebra():
    r,m,mp,b,u,up,p,z,V=s.symbols('r m mp b u up p z V')
    g2=1-2*m/r-b*b*r*r+u*u
    dg=-2*mp/r+2*m/r**2-2*b*b*r+2*u*up
    kl=-up-r*p*z/2
    kt=-u/r
    rho=(p*p+g2*z*z)/2+V
    Ric3=2*(1-g2-r*dg)/r**2
    ham=Ric3+4*kl*kt+2*kt**2-6*b*b-2*rho
    assert s.simplify(ham.subs(mp,r*r*(rho-u*p*z)/2))==0
    assert s.simplify(2*(kl+up)/r+p*z)==0
    # Exact Volterra majorant in G18.
    e,t=s.symbols('e t')
    M=(1+(t-e)*s.tan(t))/s.cos(e)**2-s.tan(e)*s.tan(t)
    assert s.trigsimp(M.subs(t,e)-1)==0
    assert s.trigsimp(M.diff(t).subs(t,e))==0
    assert s.trigsimp(M.diff(t,2)-2*M/s.cos(t)**2)==0
    # X4. Along the inbound ray in FLRW, R=a sin(chi), dchi/deta=-1.
    a,h,c,d,k,f=s.symbols('a h c d k f')
    along=lambda y: s.diff(y,a)*a*h+s.diff(y,h)*k*(1+h*h)-s.diff(y,c)*d+s.diff(y,d)*c
    R=a*c
    ldr=f*along(R)/a**2
    kdr=a*(h*c+d)/(2*f)
    assert s.expand(2*f*along(R*kdr)/a**2-((2+k)*(1+h*h)*c*c-1)).subs(d**2,1-c**2).expand()==0
    assert s.simplify(f*along(ldr)/a**2+R*f**2*(1-k)*(1+h*h)/a**4)==0
    # X7 second root, sign invariant on tilted cap.
    L,Y=s.symbols('L Y', positive=True)
    rb=(s.sqrt(12/L-3*Y**2)-Y)/2
    assert s.simplify(rb-L*rb**3/3-Y+L*Y**3/3)==0
    v=s.Symbol('v')
    assert s.factor(((h*c+v*d)**2-(d+v*h*c)**2)/(1-v*v)-h*h*c*c+d*d)==0


def certified():
    # Alternating Taylor bounds on [0,1.56] in exact rationals.
    from math import factorial
    def trig(x,offset):
        x=F(x)
        val=lambda k:sum((-1)**j*x**(2*j+offset)/factorial(2*j+offset) for j in range(k+1))
        return val(9),val(10)
    sn=lambda x:trig(x,1)
    cs=lambda x:trig(x,0)
    tl=lambda x:sn(x)[0]/cs(x)[1]
    tu=lambda x:sn(x)[1]/cs(x)[0]
    assert (F('.15')+tu('.8'))/tl('1')<F('.76')
    assert F('.15')>tu('.1') and cs('.8')[0]>cs(1)[1]
    assert cs('.1')[0]*(1-F('.055')*tu('.103'))>F('.98')
    assert (F(1)+F('.102'))/F('1.99')+F('.102001')<F('.657')
    assert F('1.09599')/2+F('.102')>F('.649')
    assert tu('.0041')<cs('1.555')[0]
    p0,p1=F(333,106),F(355,113)
    assert p1/2-F('1.4945')<F('.09599') and F('1.6055')-p0/2<F('.09599')
    assert F('1.55')+F('.005')+F('1.01')*(F('.657')+F('.054')-F('.152'))<F('2.13')
    assert F('.05')+F('1.01')*(F('1.576')+F('.657'))<p0/2+F('.8')
    assert F('1.6055')+F('1.01')*(F('.657')-F('.102'))<p0/2+F('.8')
    assert F('1.602001')+F('1.01')*F('.657')<p0/2+F('.8')
    assert 1/cs('.152001')[0]**2<F('1.03') and tu('.152001')<F('.16')
    assert cs('1.401')[0]>F('.168') and sn('1.5515')[0]>F('.999')
    C=F('1.03')/F('.168')+(F('1.03')*F('1.5525')+F('.16'))/F('.168')**2
    assert C<70 and F('.168')*(F('.999')-F('.005')*70)>F('.109')
    # Strict margins in the separate vacuum-end construction.
    assert (tu(F('2.4')-p0/2)+F('.02'))/tl('.968') < F('.78')
    assert F('1.510')-F('1.01')*F('.845')>F('.656')


def initial_data():
    cap=rows('cap')
    prev=-1
    for row in cap:
        c,e,a,z,v,r,n,g=row.values()
        assert g>0 and n+g>0 and r>prev and 0<=v<.76 and e<-.64
        near(a*sin(c),r)
        near((n*n-g*g)+1,sin(c)**2/cos(z)**2)
        prev=r
    assert sum(x['nr']<x['Gamma'] and y['nr']>=y['Gamma'] for x,y in zip(cap,cap[1:]))==1
    layer=rows('layer')
    near(layer[0]['r'],cap[-1]['r'])
    near(layer[0]['nr'],cap[-1]['nr'])
    near(layer[0]['Gamma'],cap[-1]['Gamma'])
    D=[]
    for row in layer:
        r,m,u,g,p,z,anti=row.values()
        assert u>g>.16 and anti>.66
        near(g*g,1-2*m/r-.0025*r*r+u*u)
        D.append(r*r*((p*p+g*g*z*z)/4-u*p*z/2))
    # Independent Simpson integration of the matter and momentum sources.
    integral=(layer[-1]['r']-layer[0]['r'])/(3*(len(D)-1))*(D[0]+D[-1]+4*sum(D[1:-1:2])+2*sum(D[2:-1:2]))
    near(integral,layer[-1]['m']-layer[0]['m'],1e-11)
    near(layer[-1]['Gamma'],1)
    near(layer[-1]['m'],layer[-1]['r']**3*layer[-1]['normal_phi']**2/12)
    joint=rows('matching')
    for line in joint:
        assert line['min_Gamma']>.16 and line['min_nr2_minus_Gamma2']>.65
        near(line['Gamma_residual'],0)
    for i in (0,3,6): near(joint[i]['H_exterior'],joint[i+2]['H_exterior'],5e-10)


def beams():
    beams=rows('beam')
    for row in beams:
        n,r,d1,d2,ell,c,f,r1,r2=row.values()
        assert c>r*d1 and 0<d2-f<(1.00271-r)*(1-.0075*r*r)/(r*d1)
        assert ell>r*d1/(1-.0075*r*r)
    for r in ('residual_cross','residual_focus'):
        assert abs(beams[-1][r])<7e-8
        for p,q in zip(beams,beams[1:]): assert 3.8<p[r]/q[r]<4.2
    past=rows('past')
    for row in past:
        a,t,rad,dm,u,c,rc,lim=row.values()
        near(a+t,c+u)
        assert dm>0 and rad<rc and a>2
        near(rad/dm,lim)
    near(past[0]['past_bound'],.24876254,2e-8)
    near(past[0]['chi_intersection'],1.5)
    near(past[-1]['eta_intersection'],0)
    assert past[0]['r_start']<past[-1]['r_start']<past[-1]['r_intersection']<past[0]['r_intersection']


def chord():
    t,x,c,d,z=s.symbols('t x c d z', positive=True)
    assert s.simplify(3*s.integrate((c+(d-c)*t)**2,(t,0,1))-(c*c+c*d+d*d))==0
    boundary=(s.sqrt(12/z**2-3)-1)/2
    assert s.simplify(z**2*(1+boundary+boundary**2)-3)==0
    # Inverting the inequality at z=3/2. x(y)=y/(1+y), y=P/L.
    y=F(359,1000)
    x=y/(1+y)
    assert F(9,4)*(1+x+x*x)>3
    # X14 for every allowed f: ratio of final sign terms is bounded by
    # 2 B^2 / L^2 < 2 delta - delta^2. Rational checks including x=1.
    for i in range(1,101):
        x=F(i,100)
        for d in (F(1,5),F(1,100),F(1,10**7)):
            assert (1-d)*(1-x)-2<0 and 1-3*d>0
            assert (1-d)*x*d*d/2 < 2*d-d*d
    values=rows('chord')
    for line in values:
        n,a,b,h,p,x,head,start,finish,penalty,residual=line.values()
        near(head,1-.0075*(a*a+a*b+b*b)/3)
        near(x,p/(p+h))
        near(h*head-start-finish-penalty,residual)
        assert 0<x<a/b<1 and start>0 and finish>0 and penalty>0
    for one,two in zip(values,values[1:]):
        assert 3.96<one['residual']/two['residual']<4.04
    assert abs(values[-1]['residual'])<1.7e-8
    near(values[-1]['a'],rows('past')[0]['r_start'])
    near(values[-1]['b'],rows('past')[0]['r_intersection'])
    near(values[-1]['past_upper'],rows('past')[0]['past_bound'])
    near(values[-1]['L'],1.20664575,4e-8)


def response():
    vals=rows('response')
    d=json.loads((base/'assets/neck-data.js').read_text().split('=',1)[1].strip()[:-1])
    assert len(d['path'])==1553 and len(d['cap'])==403
    # Verify every chart coordinate against the physical data, including the signs of both expansions.
    for vals_cap,record in zip(d['cap'],rows('cap'),strict=True):
        c,e,a,z,v,r,n,g=record.values()
        for value,ref in zip(vals_cap,[c,e,n+g,n-g,a],strict=True):
            near(value,ref)
    for vals_beam,record in zip(d['beams'],rows('past'),strict=True):
        for value,ref in zip(vals_beam,record.values(),strict=True):
            near(value,ref)
    assert d['path'][0][2]<.0041 and d['path'][50][2]<-.09599
    assert d['path'][-1][2]>0
    assert abs(d['gain']-.178632)<5e-7
    assert len(vals)==4
    for v in vals:
        near(v['gain'],v['gain_axis'],5e-12)
        near(v['gain'],v['direct']-v['scattering'])
        assert v['gain']>.1/d['path'][0][1]**2
    near(vals[-1]['gain'],d['gain'])
    near(vals[-1]['gain'],vals[-2]['gain'],1.2e-8)
    # Invert the late solution by quadrature in arccos q independently of RK4.
    mp.mp.dps=40
    b=mp.mpf('0.05')
    a=b**2/10
    fun=lambda x:mp.sqrt((mp.cos(x)**2+a*a)/(mp.cos(x)**2+a*a*b*b))
    ir=mp.quad(fun,[0,mp.mpf('.1')])
    end=mp.quad(fun,[0,1,mp.pi/2-10*a,mp.pi/2])
    near(d['I'],ir)
    near(d['future'],end)
    near(mp.quad(fun,[0,mp.acos(vals[-1]['q_read'])]),mp.mpf('1.5')-ir,1e-11)
    for t,q,z in d['path'][52::37]:
        near(q*q/cos(z)**2,b*b+(1-b*b)*(1+a*a)*q*q/(q*q+a*a),1e-9)


if __name__=='__main__':
    for fn in (algebra,certified,initial_data,beams,chord,response):
        fn()
        print('OK',fn.__name__)
