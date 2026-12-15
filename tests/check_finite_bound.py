"""Independent coordinate and integrating factor identities for finite-bound.md."""
import sympy as s


def zero(e):
    assert s.factor(e) == 0, e


# Start in a smooth double-null chart. O = Omega^2.
r, p, q, O, P, W, sig_u, sig_v = s.symbols("r p q O P W sig_u sig_v")
ru, rv = -p/(2*r), -q/(2*r)
du = {r:ru, p:2*sig_u*p+P**2-2*ru**2, q:O/2, O:2*sig_u*O, W:q*P/(2*r*r)}
dv = {r:rv, p:O/2, q:2*sig_v*q+W**2-2*rv**2, O:2*sig_v*O, P:p*W/(2*r*r)}
diff = lambda f, rule: sum(s.diff(f,x)*v for x,v in rule.items())
radial = lambda f: diff(f,du)/ru
D = lambda f: diff(f,dv)
A = p*q/(r*O)
m = (A+r)/2
zero(diff(m,du)-q*P**2/(2*r*O))
zero(D(m)-p*W**2/(2*r*O))
zero(diff(A,du)-A*P**2/p-p/(2*r))
zero(D(A)-A*W**2/q-q/(2*r))
b = r*O/p
F = 1-2*m/r
X = P/ru
lam = rv
zero(F-2*lam/b)
zero(radial(b)/b-X**2/(2*r))
zero(radial(2*r*lam)-b)
zero(radial(m)-F*X**2/4)
zero(D(m)-W**2/(2*b))
zero(D(X)+radial(lam)*X+W/r)
zero(radial(W)+lam*X/r)
zero(D(r*F)-b*F/2+W**2/b)
zero((rv-ru*dv[q]/du[q]-W**2/b).subs(q,0))

# Flow on a ray. J starts at 1 and its generator is lambda_r.
G, ri = s.symbols('G ri', positive=True)
J = ri*G/r
zero(diff(J, {r:lam,G:b*G/(2*r)})-J*radial(lam))
zero(diff(r*F/G,{**dv,G:b*G/(2*r)})+W**2/(b*G))
# The coefficient in the construction as the preparation radius tends to one.
rho,E = s.symbols('rho E',positive=True)
D1 = 1-rho**2
coef = 2*s.sqrt(2)*s.sqrt(E/D1)/(2*D1)**s.Rational(1,4)
zero(coef**4-32*E**2/D1**3)
print('Double-null equations, radial gauge, marginal curve, weights and scaling passed.')
