"""Independent analytic, numerical and transcription checks for Supplement 30."""
import csv
import json
from pathlib import Path

import sympy as s
import mpmath as mp

ROOT=Path(__file__).resolve().parents[1]


def rows(name):
    with (ROOT/'data'/('affine-'+name+'.csv')).open() as f:
        return [{k:float(v) for k,v in r.items()} for r in csv.DictReader(f)]


def near(a,b,tol=1.e-10):
    assert abs(a-b)<tol,(a,b,tol)


def equations():
    # Substitute the original Einstein and scalar equations (P7), e^(2 sigma)=2c.
    r,c,p,h,U,V,z,t,w=s.symbols('r c p h U V z t w',positive=True)
    mixed=-p*h/r+c*(r*r-1)/(2*r)
    logmix=2*p*h/r**2+c/r**2-U*V
    phiuv=-(p*V+h*U)/r
    assert s.simplify(2*p*h+2*r*mixed-c*(r*r-1))==0
    assert s.simplify(logmix+mixed/r-p*h/r**2-c*(1+r*r)/(2*r*r)+U*V)==0
    assert s.simplify(mixed*z+p*V+h*U+r*phiuv-mixed*z)==0
    # Propagation C_v: t=(log c)_v and w=r_vv
    dv_mix=sum(s.diff(mixed,x)*y for x,y in [(p,mixed),(h,w),(r,h),(c,t*c)])
    cv=w-t*h+r*V**2/2
    c_u=dv_mix-logmix*h-t*mixed+p*V**2/2+r*V*phiuv
    assert s.simplify(p*cv+r*c_u)==0
    mass=r/2*(1-r*r/3+2*p*h/c)
    mv=sum(s.diff(mass,x)*y for x,y in [(p,mixed),(h,w-cv),(r,h),(c,t*c)])
    assert s.simplify(mv+r*r*p*V**2/(2*c))==0


def kottler():
    # Verify logarithmic derivative of A18, both horizon masses and the affine chart.
    x,y=s.symbols('x y',positive=True)
    b=s.sqrt(3/(1+x+x*x))
    a=x*b
    K=(b*b-1)/(2*b)
    J=(1-a*a)/(2*a)
    F=1-b*(1-b*b/3)/(y*b)-(y*b)**2/3
    assert s.simplify(a*(1-a*a/3)-b*(1-b*b/3))==0
    assert s.simplify(F+(y-x)*(y-1)*(y+1+x)*b**2/(3*y))==0
    j=s.factor(K/J)
    assert s.simplify(1/(y-1)-j/(y-x)+(j-1)/(y+1+x)+2*K*b/F)==0
    assert s.simplify((1-a)**2*(2+a)/6-(s.Rational(1,3)-a/2*(1-a*a/3)))==0
    # Independent integration via the regularized logarithm.
    mp.mp.dps=40
    a=mp.sqrt(mp.mpf(3)/7)
    b=2*a
    k=(b*b-1)/(2*b)
    j=(1-a*a)/(2*a)
    V=mp.quad(lambda t:(1-j*t/a)**(-1-k/j),[0,mp.mpf('0.25')])
    r=mp.mpf(str(rows('summary')[0]['limit_probe']))
    # (6 K r / ((r-A)(r+A+B)) - 1)/(r-B), after cancellation.
    logterm=mp.quad(lambda y:(6*k-y-2*b)/((y-a)*(y+a+b)),[b,r])
    near((r-b)/k*mp.exp(logterm),8*V,1e-12)


def radii():
    traj=rows('radii')
    assert len(traj)==21
    for row in traj:
        x,eps,a,p,d,m,B,b,du,dv,gap=row.values()
        near(a/(p+a),x)
        near(B**2*(1+x+x*x),3)
        near(m,a/2*(1-a*a/3+2*p*d))
        assert 0<m<1/3 and d>0 and 0<a<1
        near(b,a+p-(p+eps**4)*eps/2,3.e-12)
        near(du,-eps**4,1e-12)
        assert du<0 and dv<0 and gap>0
        assert 0<2*a*d-2*b*dv<1-(a*a+a*b+b*b)/3
        assert b<B and b>=(1-2*eps)*B-1e-12
    for i in range(0,len(traj),3):
        a,b,c=traj[i:i+3]
        assert a['margin']>b['margin']>c['margin']


def convergence():
    steps=rows('convergence')
    summaries=rows('summary')
    assert len(steps)==30 and len(summaries)==6
    for i,line in enumerate(summaries):
        run=steps[5*i:5*i+5]
        for v in run:
            assert v['eps']==line['eps']
        assert run[-1]['mass_sampled']<4e-11 and run[-1]['focus_sampled']<4e-11
        assert run[-1]['mass_sampled']<run[0]['mass_sampled']*1e-5
        for key in ('r_probe','ru_probe','rv_probe'):
            near(run[-1][key],run[-2][key],1e-8)
            near(line[key],run[-1][key])
        assert line['ru_S']<0 and line['rv_S']<0
        assert line['ru_probe']>0 and line['rv_probe']>0 and line['r_probe']>line['b']
        near(line['ru_S'],-line['eps']**4,5e-13)
    for a,b in zip(summaries,summaries[1:]):
        assert b['b']>a['b']
        assert abs(b['limit_probe']-b['r_probe'])<abs(a['limit_probe']-a['r_probe'])


def charts():
    data=json.loads((ROOT/'assets/affine-data.js').read_text().split('=',1)[1].strip()[:-1])
    trace=rows('evolution')
    assert len(trace)==193*6 and len(data['limit'])==129
    for item,summary in zip(data['cases'],rows('summary'),strict=True):
        for k in ('eps','b','du','dv'):
            near(item[k],summary[{'du':'ru_S','dv':'rv_S'}.get(k,k)])
        seq=[r for r in trace if r['eps']==item['eps'] and r['u']>=1]
        assert len(seq)==129
        for pt,row in zip(item['path'],seq,strict=True):
            for v,k in zip(pt,['u','r_axis','r_probe','ru_probe','rv_probe'],strict=True):
                near(v,row[k])
        near(seq[-1]['r_probe'],summary['r_probe'])
        assert seq[0]['rv_probe']<0 and seq[-1]['rv_probe']>0
        near(data['limit'][-1],summary['limit_probe'])


def flux():
    vals=rows('flux')
    d=json.loads((ROOT/'assets/affine-data.js').read_text().split('=',1)[1].strip()[:-1])
    assert len(vals)==18
    # Exact small-width limits. For x=1/2 the plateau has height 1/tau in P.
    t=s.symbols('t',positive=True)
    B=s.sqrt(s.Rational(12,7))
    p=(1-t*t)*B/2
    L=B*t*t+p*t/2
    U=L+t**5/2
    P=2*(p+t**4)/(t*(1-4*t)*((1-t*t)*(B-t*B/2)-t**5))
    assert s.simplify(s.limit(L/t,t,0)-B/4)==0
    assert s.simplify(s.limit(U*P,t,0)-B/4)==0
    for row,point in zip(vals,d['flux'],strict=True):
        for var,ref in zip(row.values(),point,strict=True): near(var,ref,1e-12*max(1,abs(ref)))
        a,v,w,m,M,lb,z,Z,target=row.values()
        assert v<=w and lb>=0 and lb<m<M
        near(m*a,1)
        near(z,float((L/t).subs(t,a)))
        near(Z,float((U*P).subs(t,a)))
        near(target,float(B/4))
        # Enclosures must contract from above with a fixed limiting coefficient.
        assert target<z<Z
    for one,two in zip(vals,vals[1:]):assert two['product_max']<one['product_max']
    assert vals[-1]['product_max']/vals[-1]['coefficient']<1.00001
    for r,row in zip(rows('radii'),d['radii'],strict=True):
        for a,b in zip(r.values(),row,strict=True):near(a,b)


if __name__=='__main__':
    for fn in (equations,kottler,radii,convergence,charts,flux):
        fn()
        print('OK',fn.__name__)
