"""Exact sign, constraint and integration checks for notes/clock-volterra.md.

Null coordinates L=T-X, R=T+X; b=exp(p)>0. Requires SymPy.
The Gronwall bounds and continuation argument are analytical.
"""
import sympy as s


L, R, y, az = s.symbols("L R y az", real=True)
r, b, phi = [s.Function(name)(L, R) for name in ("r", "b", "phi")]
p = s.log(b)
u = s.Function("U")(phi)
du = u.diff(phi)
psi = r*phi
F = b**2*(r**2*u-1)/(4*r) - r.diff(L)*r.diff(R)/r
P = b**2/(4*r**2) + r.diff(L)*r.diff(R)/r**2 - phi.diff(L)*phi.diff(R)/2
S = F*phi - r*b**2*du/4


def eq(a, rhs=0):
    residual = s.cancel(a-rhs)
    assert residual == 0, residual


def constraint(x):
    return r.diff(x, 2) - 2*p.diff(x)*r.diff(x) + r*phi.diff(x)**2/2


def equations():
    # Direct physical metric. The angular coordinate y is cos(theta).
    coords = (L, R, y, az)
    sphere = s.diag(1/(1-y*y), 1-y*y)
    g = s.diag(s.Matrix([[0, -b**2/2], [-b**2/2, 0]]), r**2*sphere)
    inv = g.inv()
    I = range(4)
    gamma = {(i, j, k): s.cancel(sum(inv[i, h]*(
        g[h, k].diff(coords[j]) + g[h, j].diff(coords[k])
        - g[j, k].diff(coords[h]))/2 for h in I))
        for i in I for j in I for k in I}
    for i in I:
        for j in range(i, 4):
            ric = sum(gamma[a, i, j].diff(coords[a]) - gamma[a, i, a].diff(coords[j])
                      + sum(gamma[a, a, c]*gamma[c, i, j]
                            - gamma[a, j, c]*gamma[c, i, a] for c in I)
                      for a in I)
            residual = ric - phi.diff(coords[i])*phi.diff(coords[j]) - u*g[i, j]
            if i == j and i < 2:
                expected = -2*constraint(coords[i])/r
            elif i == 0 and j == 1:
                expected = -2*(p.diff(L, R)-P) - 2*(r.diff(L, R)-F)/r
            elif i >= 2:
                expected = 4*r*(r.diff(L, R)-F)*sphere[i-2, j-2]/b**2
            else:
                expected = 0
            eq(residual, expected)
    vol = b**2*r**2/2
    eq(g.det(), -vol**2)
    box = sum((vol*inv[i, j]*phi.diff(coords[j])).diff(coords[i])
              for i in I for j in I)/vol
    eq(box-du, -4*(psi.diff(L, R)-S-phi*(r.diff(L, R)-F))/(r*b**2))
    # Proper time motion for any radial tangent.
    l, v = s.symbols("Ldot Rdot", positive=True)
    velocity = s.Matrix([l, v, 0, 0])
    eq((velocity.T*g*velocity)[0], -b**2*l*v)
    for i in (0, 1):
        eq(sum(gamma[i, j, k]*velocity[j]*velocity[k] for j in I for k in I),
           2*p.diff(coords[i])*velocity[i]**2)
    print("Physical Ricci tensor, scalar wave and radial geodesic signs verified.")


def constraints():
    waves = {r.diff(L, R): F,
             b.diff(L, R): b*P + b.diff(L)*b.diff(R)/b,
             phi.diff(L, R): -(r.diff(L)*phi.diff(R)+r.diff(R)*phi.diff(L))/r - b**2*du/4}
    for x, z in ((L, R), (R, L)):
        conservation = (r*constraint(x)).diff(z)
        eq(conservation.xreplace({r.diff(x, x, z): F.diff(x)}).xreplace(waves))
    # r_LL=r_RR=r_XX/2+F, since r_T=0 on T=0 and r_TT-r_XX=4F.
    h, rx, rxx, u0 = s.symbols("h r_X r_XX U0")
    init_F = (r**2*u0-1+rx**2)/(4*r)
    init_C = rxx/2 + init_F + r*(h/(2*r))**2/2
    eq(4*r*init_C, 2*r*rxx + rx**2 + r**2*u0 - 1 + h**2/2)
    eq(init_C.subs(rxx, (1-rx**2-r**2*u0-h**2/2)/(2*r)))
    print("Both constraint propagation equations and the initial ODE verified.")


def moving_curve():
    # Test the two swept domains independently for a nonaffine timelike
    # trajectory L=u, R=u+u^2, 0<=u<=1. No choice of time parametrisation
    # affects these characteristic integrals.
    x, u = s.symbols("x u", real=True)
    l, v = u, u+u*u
    t = (l+v)/2
    for i in range(3):
        for j in range(3):
            f = L**i*R**j
            along_l = s.integrate(s.integrate(f, (R, -L, L+L**2)), (L, 0, 1))
            along_r = s.integrate(s.integrate(f, (L, -R, u)).subs(R, v)*v.diff(u),
                                  (u, 0, 1))
            cart = f.subs({L: t-x, R: t+x})
            for raw, x0, x1 in ((along_l, t-1, t-l), (along_r, v-t, 2-t)):
                sliced = s.integrate(s.integrate(cart, (x, x0, x1))*2*t.diff(u),
                                     (u, 0, 1))
                eq(raw, sliced)
    print("Both moving triangular integrals match the horizontal slices, 18 cases.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O.")
    equations()
    constraints()
    moving_curve()
