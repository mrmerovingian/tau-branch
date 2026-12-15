"""Check the identities, not the analytic continuation arguments. SymPy 1.14."""
import sympy as sp

if not __debug__:
    raise SystemExit('Run without -O')
x, z, h, v, w, G, s, m, r = sp.symbols('x z h v w G s m r', positive=True)
def prove(label, expr):
    assert sp.simplify(expr)==0, label
    print('OK', label)

d=1-x
W=1-d*z
F=sp.cos(w*z)
Q=W*F.diff(z)+d*F
prove('Q derivative',Q.diff(z)+w**2*W*F)
prove('cosine action', sp.integrate(F**2,(z,0,s))-s/2-sp.sin(2*w*s)/(4*w))
Ws=W.subs(z,s)
tail=(1-s)*(Ws**2+x*Ws+x**2)/3
prove('tail action',sp.integrate(W**2,(z,s,1))-tail)
I0=(1+x+x**2)/3
prove('chord',sp.integrate(W**2,(z,0,1))-I0)
P=1-G*z*z/4
D=P+v*z*(1-G*z*z/12)
prove('double integration', D.diff(z,2)+G*(1+v*z)/2)
u=G*s*s/2
A0=s*(1-u/3+u*u/20)
prove('rational action', sp.integrate(P**2,(z,0,s))-A0)
A=(A0+(1-u/2)**2*tail/Ws**2).subs({G:1/h,s:2*d*h})
prove('exact zeroth coefficient',sp.cancel(A).subs(h,0)-I0)
prove('J2 by rational action',sp.cancel(A.diff(h)).subs(h,0)-2*I0*d**2)
# lambda=1 radial system, c > 0. Treat all first derivatives as independent.
c, rv, ru, cv, psi = sp.symbols('c rv ru cv psi')
ruv=(c*(r**2-1)-2*ru*rv)/(2*r)
rvv=cv*rv/c-r*psi**2/2
mass=r*(1-r**2/3)/2+r*ru*rv/c
mv=sum(sp.diff(mass,a)*da for a,da in [(r,rv),(ru,ruv),(rv,rvv),(c,cv)])
prove('mass derivative',mv+r**2*ru*psi**2/(2*c))
prove('Nariai factor',sp.Rational(1,3)-r*(1-r*r/3)/2-(r-1)**2*(r+2)/6)
# h is here the width of the earlier pulse, m is int s*g_h(s)**2 ds.
Ppast, a, p, lam, b, k, xi, y, eps = sp.symbols('P a p lam b k xi y eps')
lam=(a-p*Ppast)/(Ppast+m)
prove('vacuum intercept',a-p*h-lam*(h+m)-(Ppast-h)*(p+lam))
prove('past slope limit',sp.limit(p+lam,m,0)-a/Ppast)
prove('future coordinate determinant',sp.Matrix([1+xi/k,k*y]).jacobian([xi,y]).det()-1)
prove('future slope',sp.diff(b*(1-eps**2*xi/k),xi)+b*eps**2/k)
A=(sp.sqrt(12-3*b**2)-b)/2
prove('inner Kottler root', A**2+A*b+b**2-3)
print('SymPy',sp.__version__)
