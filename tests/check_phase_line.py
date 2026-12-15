"""Four-dimensional canonical scalar with a line at the conformal end.

Run python3 -B tests/check_phase_line.py with SymPy. Check the rotated
metric directly in (theta,w,T,y), including the mixed term, without
assuming a complex continuation of a solution or using a numerical fit.
"""

import sympy as sp


Q = sp.Rational
theta, w, T, y, u = sp.symbols("theta w T y u", real=True)
kappa = sp.Symbol("kappa", positive=True)
A, P, psi, f = [sp.Function(s)(w) for s in ("A", "P", "psi", "f")]
beta, H2 = Q(1, 10), sp.Integer(4)


def zero(expr):
    value = sp.cancel(expr)
    assert value == 0, value


def jet(expr, x, n):
    return sp.expand(expr.series(x, 0, n).removeO())


def potential(a, p, x, derivative):
    da = derivative(a)
    return -da - 2*x*(derivative(da) + da*derivative(p)/p)


def metric():
    g = sp.diag(A/kappa**2, 1/(4*w*A)-P.diff(w)**2/(4*P), -P, sp.exp(2*T))
    g[1, 2] = g[2, 1] = P.diff(w)/2
    return g


def equations():
    coords = (theta, w, T, y)
    ind = range(4)
    g = metric()
    zero(g.det() + sp.exp(2*T)*P/(4*w*kappa**2))
    inv = g.inv()
    gamma = {(k, i, j): sp.cancel(sum(inv[k, m]*(
        g[m, i].diff(coords[j]) + g[m, j].diff(coords[i])
        - g[i, j].diff(coords[m])) for m in ind)/2)
        for i in ind for j in ind for k in ind}
    tr = [sum(gamma[k, k, i] for k in ind) for i in ind]

    # P A_w - A P_w = -1. Differentiate before imposing these identities.
    ap = (A*P.diff(w) - 1)/P
    app = ap.diff(w).subs(A.diff(w), ap).cancel()
    zero(app - A*P.diff(w, 2)/P)
    rule = {A.diff(w): ap, A.diff(w, 2): app,
            A.diff(w, 3): app.diff(w).subs(A.diff(w), ap).cancel()}
    strength = -P.diff(w)/(2*w*P)-P.diff(w, 2)/P+P.diff(w)**2/(2*P**2)
    V = potential(A, P, w, lambda x: x.diff(w))
    for i in ind:
        for j in range(i, 4):
            ric = sum(gamma[k, i, j].diff(coords[k]) + tr[k]*gamma[k, i, j]
                      - sum(gamma[k, i, m]*gamma[m, j, k] for m in ind)
                      for k in ind) - tr[i].diff(coords[j])
            scalar = strength if i == j == 1 else 0
            zero((sp.cancel(ric)-V*g[i, j]-scalar).xreplace(rule))

    box = sp.cancel(sum(inv[i, j]*(psi.diff(coords[i], coords[j])
                    - sum(gamma[k, i, j]*psi.diff(coords[k]) for k in ind))
                    for i in ind for j in ind))
    zero(box - 4*w*A*psi.diff(w, 2)
         - (2*A+4*w*A.diff(w)+4*w*A*P.diff(w)/P)*psi.diff(w))
    product = sp.expand(psi.diff(w)*box)
    product = product.subs(psi.diff(w, 2)*psi.diff(w), strength.diff(w)/2)
    product = product.subs(psi.diff(w)**2, strength)
    zero((product-V.diff(w)).xreplace(rule))

    # r=z f(z^2), so r_z=f+2w f_w. Its derivative in w fixes psi_w^2.
    slope = f + 2*w*f.diff(w)
    zero(strength.subs(P, w*f**2).doit() + slope.diff(w)/(w*f))
    zero(-(1-beta*w**2/(1-w)**2).diff(w)/(w*f) - 2*beta/(f*(1-w)**3))
    print("Rotated metric: Ricci (10 components), Box and scalar strength verified.")


def crossing_and_axis():
    # f+2w f_w=1-beta*w^2/(1-w)^2. The integrand defining B-1/w
    # has a removable pole, hence A and the scalar are analytic near w=0.
    radial = 1 - beta*w**2/5 - 2*beta*w**3/7
    zero(jet(radial+2*w*radial.diff(w)-1+beta*w**2/(1-w)**2, w, 4))
    p = w*radial**2
    b_regular = -H2-sp.integrate(jet((radial**-4-1)/w**2, w, 2), w)
    a = jet(p*(1/w + b_regular), w, 4)
    zero(jet(a, w, 3) - 1 + H2*w + 6*beta*w**2/5)
    v = jet(potential(a, p, w, lambda x: x.diff(w)), w, 2)
    zero(v - 3*H2 - 12*beta*w)
    zero(v.diff(w)/sp.sqrt(2*beta) - 6*sp.sqrt(2*beta))
    g = metric()
    for i, j, expected in ((1, 1, H2/4), (1, 2, Q(1, 2)), (2, 2, 0)):
        zero(jet(g[i, j].subs({A: a, P: p}).doit(), w, 1)-expected)

    # At w=w_h, use h=w_h-w. The radial coefficient of d(sqrt h)^2
    # and the angular coefficient divided by h have the same limit.
    wh, ph, h, dp = sp.symbols("w_h P_h h Pprime", positive=True)
    a_axis = h/ph  # -A_w(w_h)=1/P_h
    gw = 1/(4*(wh-h)*a_axis) - dp**2/(4*ph)
    k2 = wh/ph**2
    zero(sp.limit(4*h*gw - a_axis/(k2*h), h, 0))
    print("w=0: g_ww=1, g_wT=1/2, V=12. Axis period 2*pi verified.")


def negative_end():
    # u=1/sqrt(-w). R=f(-u^-2) is analytic there. Unlike the unrotated
    # example, P=-R^2/u^2 and d(A/P)/du=-2u/R^4.
    a = 1-beta
    radial = a + beta*u*(3*(sp.pi/2-sp.atan(u))-u/(1+u**2))/2
    zero(radial-u*radial.diff(u) - 1 + beta/(1+u**2)**2)
    r = jet(radial, u, 4)
    K2 = sp.Symbol("K2", positive=True)  # -lim A/P
    b = -K2 - sp.integrate(jet(2*u/r**4, u, 2), u)
    p = -r**2/u**2
    lapse = jet(-r**2*b, u, 3)/u**2

    def dw(expr):
        return u**3*expr.diff(u)/2

    v = jet(potential(lapse, p, -u**-2, dw), u, 3)
    zero(v - 3*a**2*K2 - 8*a*beta*K2*u**2)
    slope2 = 2*beta/(radial*(1+u**-2)**3)*(2/u**3)**2
    zero(sp.limit(slope2, u, 0) - 8*beta/a)
    zero(v.diff(u, 2).subs(u, 0)/(8*beta/a) - 2*a**2*K2)
    # 1-f(-t)<=beta min(t^2/5,1), hence int (f^-4-1)dt/t^2 <1.
    assert 4*beta*a**-5*(Q(1, 5)+1) < 1 and H2-1 == 3
    # For t>=1, f and r_z >=a. For 0<t<=1 use (f*r_z)^2>=1-2.4*beta*t^2.
    assert a**4*4 > 1 and 3-4*Q(12, 5)*beta > 0
    print("Negative end: K2>3, V=3(1-beta)^2 K2, V'=0, V''=2(1-beta)^2 K2.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O.")
    equations()
    crossing_and_axis()
    negative_end()
