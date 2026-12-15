"""Exact bounds, symbolic identities and independent integration for reach."""
from fractions import Fraction as F
from math import isqrt
from pathlib import Path
import csv
import mpmath as mp
import sympy as sp

DATA = Path(__file__).resolve().parents[1]/"data"


def certify():
    # r0/M is the smaller root of r^2-132r+216.
    q = 10**15
    r = 1657168231418350
    poly = lambda n: n*n-132*n*q+216*q*q
    assert poly(r) > 0 > poly(r+1)
    assert F((r+1)**2,72*q*q) < F(1,25)
    assert F(2*q,r+1)-1 > F(1,5)
    # b(u²) = 2/r0 - u² + (r0²/216)u^6 in M units.
    a0,a1 = 2*q*q//(r+1), 2*q*q//r+1
    c0,c1 = r*r//(216*q), (r+1)**2//(216*q)+1
    n = 32768
    m = 2*n
    den = q*m**6
    W0 = W1 = P0 = P1 = 0
    for i in range(1,m,2):
        z = i*i
        lo = a0*m**6 - q*z*m**4 + c0*z**3
        hi = a1*m**6 - q*z*m**4 + c1*z**3
        assert hi >= lo > den//5
        lower = isqrt(4*q*q*den//hi)
        upper = isqrt(4*q*q*den//lo)+1
        W0 += lower
        W1 += upper
        P0 += z*lower
        P1 += z*upper
    # Composite midpoint rule with sup |f''| < 500 for either integrand.
    err = F(500,24*n*n)
    wa, wb = F(W0,q*n)-err, F(W1,q*n)+err
    ta = (F(P0,q*n*m*m)-err)*F(r,q)
    tb = (F(P1,q*n*m*m)+err)*F(r+1,q)
    assert F("2.2794995") < wa < wb < F("2.2794997")
    assert F("1.5221846") < ta < tb < F("1.5221848")
    def cosine(x,nterms):
        v = total = F(1)
        for i in range(1,nterms):
            v *= -x*x/(2*i*(2*i-1))
            total += v
        return total
    assert (1-cosine(wa,13))/2 > F("0.8254248")
    assert (1-cosine(wb,12))/2 < F("0.8254250")
    print("B1 intervals, angle",float(wa),float(wb),"proper time",float(ta),float(tb))

def check_algebra():
    # Radial Einstein tensor calculated with an arbitrary Hessian of r in a normal frame.
    r, f, h00, h01, h11, lam, v = sp.symbols("r f h00 h01 h11 lam v",real=True)
    norm = -f**2
    common = 2*(h11-h00)/r + (norm-1)/r**2 + lam
    p, j = common-2*h11/r, -2*h01/r
    assert sp.simplify(norm-2*r*(h00+v*h01) - (1-lam*r*r+r*r*(p+v*j))) == 0
    X,Y=sp.symbols("X Y")
    assert sp.expand(X**2+Y**2+2*v*X*Y-(X+v*Y)**2-(1-v*v)*Y**2)==0
    # Hawking mass and mixed derivative in future double-null coordinates.
    u,w,O,G,S=sp.symbols("r_u r_v Omega dlogOmega_u norm_phi_u_squared")
    mass_r=(1+4*u*w/O**2-lam*r*r)/2
    uu=2*G*u-r*S/2
    uv=(O**2*(lam*r*r-1)/4-u*w)/r
    m_u=mass_r*u+2*r*(w*uu+u*uv-2*G*u*w)/O**2
    assert sp.simplify(m_u+r*r*w*S/O**2)==0
    assert sp.simplify(2*r*uv+2*u*w-O**2*(lam*r*r-1)/2)==0
    # Coefficients of the two threshold expansions.
    x,b=sp.symbols("x beta")
    moment=lambda k: sp.binomial(2*k,k)/4**k
    square=sp.expand((1+x+x**2)**2)
    c1=sum(moment(k) for k in range(3))/6
    c2=sum(square.coeff(x,k)*moment(k) for k in range(5))/24
    assert c1==sp.Rational(5,16) and c2==sp.Rational(515,3072)
    assert 2*(c2-c1)/c1==-sp.Rational(89,96)
    z=b*(1-sp.cos(x))/2+lam*b**3*x**8/5376
    assert sp.series(z.diff(x,2)+z-b/2-2*lam*z**3/3,x,0,8).removeO()==0
    assert sp.diff(b*(x-sp.sin(x))/2+lam*b**3*x**9/48384,x)==z
    # Density, dominant energy and shift near the regular centre.
    M,a=sp.symbols("M a",positive=True)
    mass=2*M/sp.pi*(sp.atan(r/a)-a*r/(r*r+a*a))
    rho=8*M*a/sp.pi/(r*r+a*a)**2
    assert sp.simplify(2*mass.diff(r)/r**2-rho)==0
    assert sp.simplify(-mass.diff(r,2)/r-rho*(r*r-a*a)/(r*r+a*a))==0
    assert sp.limit(2*mass/r**3,r,0)==8*M/(3*sp.pi*a**3)
    F0=(1-r*r-2*mass/r).subs({a:sp.Rational(1,50),M:sp.Rational(1,10)})
    assert F0.subs(r,sp.Rational(1,10)).evalf() < 0
    assert F0.diff(r).subs(r,sp.Rational(2,5)).evalf()>0>F0.diff(r).subs(r,sp.Rational(3,5)).evalf()
    print("D5, D10, S3, C5, C7–8, DEC stress and centre checked")


def table(name):
    with (DATA/("reach"+name+".csv")).open(encoding="utf-8") as f:
        return [[mp.mpf(x) for x in row] for row in list(csv.reader(f))[1:]]


def comparison():
    # Direct substitution y=u², no import from the generator.
    mp.mp.dps=35
    R=mp.tanh((mp.atanh(6/mp.sqrt(216))-mp.atanh(3/mp.sqrt(216)))/2)*mp.sqrt(216)
    l=R*R/72
    d=2/R-1+l/3
    def weight(u,lam=l,d0=d):
        return 2/mp.sqrt(d0+1-u*u-lam*(1-u**6)/3)
    caps,joint,border=map(table,('','-joint','-threshold'))
    assert [len(t) for t in (caps,joint,border)]==[201,121,103]
    errs=[]
    def close(a,b,tol=mp.mpf("4e-12")):
        gap=abs(a-b)
        assert gap<tol,(a,b,gap)
        errs.append(gap)
    for i,(x,w,degs,cap,t,tail) in enumerate(caps):
        close(x,mp.mpf(i)/200,mp.mpf('1e-16'))
        close(degs,w*180/mp.pi)
        close(cap,(1-mp.cos(w))/2)
        close(t+tail,caps[0][4])
        if i%20==0:
            close(w,mp.quad(weight,[mp.sqrt(x),1]))
            close(tail,R*mp.quad(lambda u:u*u*weight(u),[0,mp.sqrt(x)]))
    for i,(ell,L,t,C) in enumerate(joint):
        close(t+ell*L,C,mp.mpf("2e-10"))
        if i:
            assert joint[i-1][1]<L and joint[i-1][2]>t
        if i%15==0:
            f=lambda u:weight(u)/mp.sqrt(u**4+ell**2)
            close(L,mp.quad(lambda u:ell*f(u),[0,.1,1]))
            close(t,mp.quad(lambda u:u**4*f(u),[0,.1,1]))
    for i,(lam,dc,ratio,delta,z,t,coefficient) in enumerate(border):
        if i:
            assert border[i-1][1]<dc
        close(ratio,dc/lam**2)
        close(coefficient,t/delta**3)
        if i in (0,1,2,5,11,27,52,82,102):
            def W(d0):
                return mp.quad(lambda u:weight(u,lam,d0),[0,.9,.9999,1])
            close(W(dc),mp.pi)
            close(W(dc/4),mp.pi+delta)
            close(delta,mp.quad(lambda u:weight(u,lam,dc/4),[0,mp.sqrt(z)]))
            close(t,mp.quad(lambda u:u*u*weight(u,lam,dc/4),[0,mp.sqrt(z)]))
            if lam<1:
                dN=2/(3*mp.sqrt(lam))-1+lam/3
                close(W(dN),2*mp.atanh(mp.sqrt(3*mp.sqrt(lam)/(2+mp.sqrt(lam)))))
    assert abs(border[0][2]/(5*mp.pi/32)**2-1+mp.mpf(89)/960000)<mp.mpf("3e-8")
    print("201 radii, 121 support lines, 103 thresholds; selected quadratures + identities, max abs error",mp.nstr(max(errs),6))


if __name__=="__main__":
    certify()
    check_algebra()
    comparison()
