"""Conformal Einstein-Klein-Gordon identities for the sign experiment.

8 pi G=1, Lambda=3 H^2, mass^2=2 H^2. Symbols b=exp(a), p=psi.
The curl convention is (dP)_TX = partial_T P_X - partial_X P_T.
Requires SymPy. No numerical substitutions in the evolution identities.
"""
import sympy as sp


T, X, y, az = sp.symbols("T X y az", real=True)
H = sp.Symbol("H", positive=True)
q, p, b, w = [sp.Function(s)(T, X) for s in ("q", "psi", "b", "w")]
phi = q*p
h = sp.diag(-b*b, b*b)
hi = h.inv()
x = (T, X)


def grad(f):
    return sp.Matrix([f.diff(i) for i in x])


def dot(u, v):
    return (u.T*hi*v)[0]


def wedge(u, v):
    return u[0]*v[1] - u[1]*v[0]


def connection(metric, coords):
    inv = metric.inv()
    I = range(len(coords))
    return {(i,j,k): sp.cancel(sum(inv[i,l]*(
        metric[l,j].diff(coords[k]) + metric[l,k].diff(coords[j])
        - metric[j,k].diff(coords[l]))/2 for l in I))
            for i in I for j in I for k in I}


dq, dp, dphi = map(grad, (q, p, phi))
Z, U, V = dot(dq, dq), dot(dq, dp), dot(dp, dp)
Y = 1 - H**2*p**2/2 + q*w
C = 3*Y - 1 + H**2*p**2
F = (Y*p**2 - V)/2
G = q*p*Y + U
J = F*dq + G*dp
E = Z + H**2 - q**2*Y
P = grad(w) - J
gam = connection(h, x)
hess = sp.Matrix(2, 2, lambda i,j: q.diff(x[i], x[j])
                 - sum(gam[k,i,j]*dq[k] for k in range(2)))
D = 2*hess - q*(dphi*dphi.T + h*(C-dot(dphi, dphi)/2))

# Only the three wave equations and P_T=0 are imposed. In particular, the
# curvature checks below do not use E=0, D=0 or P_X=0 as substitutions.
box_a = C - 1 - dot(dphi, dphi)/2
waves = {q: q*C, p: (1-Y-H**2*p**2)*p,
         b: b*box_a + dot(grad(b), grad(b))/b}
second = {f.diff(T, 2): f.diff(X, 2) - b**2*rhs for f, rhs in waves.items()}
third = {lhs.diff(t): rhs.diff(t) for lhs, rhs in second.items() for t in x}
third[w.diff(T, X)] = J[0].diff(X)
first = {w.diff(T): J[0]}


def reduce_expr(expr):
    return sp.cancel(expr.xreplace(third).xreplace(second).xreplace(first))


def zero(expr):
    reduced = reduce_expr(expr)
    assert reduced == 0, reduced


def propagation():
    zero(P[0])
    zero((hi*D).trace())
    div = sp.Matrix([sum(hi[i,l]*(D[i,j].diff(x[l]) -
        sum(gam[k,l,i]*D[k,j] + gam[k,l,j]*D[i,k] for k in range(2)))
        for i in range(2) for l in range(2)) for j in range(2)])
    M = p*p*dq/2 + q*p*dp
    for residual in grad(E) - D*hi*dq - q*E*M + q**3*P:
        zero(residual)
    for residual in div - E*(p*p*dq/2 - q*p*dp) - 3*q*q*P:
        zero(residual)
    # Check both the curl before eliminating partial_X P_T and the time
    # equation for the sole remaining component P_X.
    zero(P[0].diff(X))
    curl = P[1].diff(T) - P[0].diff(X)
    zero(curl + q*wedge(P, M) + wedge(D*hi*dp, dp)/2)
    zero(P[1].diff(T) - q*P[1]*M[0] + wedge(D*hi*dp, dp)/2)
    for s in (-1, 1):
        u = D[0,0] + s*D[0,1]
        zero(b**2*(div[0]+s*div[1]) + u.diff(T) - s*u.diff(X))
    print("dE, div D, dP (TX), P_T=0 and both transport signs verified.")


def physical():
    # y=cos(theta) makes the round unit sphere rational in the angular chart.
    coords = (T, X, y, az)
    g0 = sp.diag(h, 1/(1-y**2), 1-y**2)
    g = g0/q**2
    inv = g.inv()
    cg = connection(g, coords)
    I = range(4)
    for i in I:
        for j in range(i, 4):
            ric = sum(cg[a,i,j].diff(coords[a]) - cg[a,i,a].diff(coords[j]) +
                      sum(cg[c,i,j]*cg[a,c,a] - cg[c,i,a]*cg[a,j,c] for c in I)
                      for a in I)
            err = ric - phi.diff(coords[i])*phi.diff(coords[j]) - H**2*(3+phi**2)*g[i,j]
            want = (D[i,j]/q if j < 2 else 0) - 3*E*g[i,j]
            zero(err - want)
    vol = b*b/q**4
    zero(g.det() + vol**2)
    box = sum((vol*inv[i,i]*phi.diff(coords[i])).diff(coords[i]) for i in I)/vol
    zero(box - 2*H**2*phi + 2*q*p*E)
    print("All ten physical Ricci residuals and the massive wave residual verified.")


def initial():
    # Arbitrary spatial label X, d ell = r b dX, p_T=b r^2 Pi. This covers
    # both conformal arclength and a fixed label on the support of the data.
    # The equations for the mass and radius are regular at turning spheres.
    mass, speed = sp.symbols("mass speed", real=True)
    data = {b.diff(T): 0, q.diff(T): 0, q.diff(T, X): 0,
            p: 0, p.diff(X): 0, p.diff(T): speed, w: -2*mass,
            w.diff(X): q.diff(X)*speed**2/(2*b**2),
            q.diff(X, 2): q.diff(X)*b.diff(X)/b + b**2*(q-3*mass*q**2)
                          + q**3*speed**2/4}
    for expr in (*D, *P):
        assert sp.cancel(reduce_expr(expr).xreplace(data)) == 0
    expected = q.diff(X)**2/b**2 - q**2 + H**2 + 2*mass*q**3
    assert sp.cancel(E.xreplace(data)-expected) == 0
    assert sp.cancel(E.diff(X).xreplace(data)) == 0
    print("Regular initial relations checked without dividing by q_X.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O.")
    propagation()
    physical()
    initial()
