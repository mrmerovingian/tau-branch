"""Run with python3 -B tests/check_cosmic_geometry.py (SymPy).

Independent algebra check for notes/cosmic-edge.md.  In units 8 pi G=1
the massless system is Ric=3H^2 g+dphi*dphi, Box phi=0.  We compute the
four-dimensional Ricci tensor from the metric and its connection, then
substitute first-order evolution and the spatial constraint.  No field
equation is divided by a derivative of phi.  The last checks concern
coefficients in expansions only.  They do not prove existence or estimates
for the remainders.
"""

from functools import lru_cache

import sympy as sp


def zero(value, label):
    residual = sp.cancel(value)
    if residual != 0:
        residual = sp.trigsimp(residual)
    if residual != 0:
        raise AssertionError(f"{label}: {residual}")


def geometry(coords, metric, inverse):
    """Levi-Civita connection, Ricci tensor and wave operator, signature -+++."""
    indices = range(len(coords))

    @lru_cache(None)
    def gamma(a, b, c):
        return sp.cancel(sum(
            inverse[a, d] * (metric[c, d].diff(coords[b])
                             + metric[b, d].diff(coords[c])
                             - metric[b, c].diff(coords[d]))
            for d in indices if inverse[a, d] != 0) / 2)

    def ricci(a, b):
        return sp.cancel(sum(
            gamma(c, a, b).diff(coords[c]) - gamma(c, a, c).diff(coords[b])
            + sum(gamma(c, c, d) * gamma(d, a, b)
                  - gamma(c, b, d) * gamma(d, a, c) for d in indices)
            for c in indices))

    def wave(f):
        return sp.cancel(sum(
            inverse[a, b] * (f.diff(coords[a], coords[b])
                             - sum(gamma(c, a, b) * f.diff(coords[c])
                                   for c in indices))
            for a in indices for b in indices if inverse[a, b] != 0))

    return ricci, wave


def diagonal():
    q, T, theta, az = coords = sp.symbols("q T theta az", real=True)
    H = sp.Symbol("H", positive=True)
    A, B, phi, U, W = [sp.Function(n)(q, T) for n in ("A", "B", "phi", "U", "W")]
    # B=A exp(b), U=phi_q, W=phi_T/B.  q decreases to the future.
    J = (A-H**2)/q
    b = sp.log(B/A)
    c, L = 1/B, (q+3*J)/A
    S = 1+A*(U**2+W**2)/2
    aq, bq = 3*J+q*S, B*L
    uq = 2*U/q + c*W.diff(T) - L*U
    wq = c*U.diff(T) - L*W
    constraint = q*A*B*U*W
    E = A.diff(T)-constraint
    flow = {A.diff(q): aq, B.diff(q): bq, U.diff(q): uq, W.diff(q): wq}
    zero((J.diff(q)-2*J/q).xreplace(flow)-S, "J evolution")
    zero(b.diff(q).xreplace(flow)+q*(U**2+W**2)/2, "b evolution")
    zero((B*U).diff(q).xreplace(flow)-2*B*U/q-W.diff(T), "P evolution")
    zero((B*W).diff(q).xreplace(flow)-U.diff(T), "scalar compatibility")
    # Here E can be nonzero.  In particular A_T is still free.
    eq = aq.diff(T)-constraint.diff(q).xreplace(flow)
    zero(eq-(3/q+q*(U**2+W**2)/2)*E, "constraint propagation")

    g = sp.diag(-1/A, B**2/A, 1, sp.sin(theta)**2)/q**2
    inv = sp.diag(-A, A/B**2, 1, 1/sp.sin(theta)**2)*q**2
    ricci, wave = geometry(coords, g, inv)
    red = {
        **flow,
        A.diff(T): constraint,
        A.diff(T, 2): constraint.diff(T).subs(A.diff(T), constraint),
        A.diff(q, 2): aq.diff(q).xreplace(flow),
        B.diff(q, 2): bq.diff(q).xreplace(flow),
        phi.diff(q): U, phi.diff(T): B*W,
        phi.diff(q, 2): uq, phi.diff(T, 2): (B*W).diff(T)
    }
    for i in range(4):
        for j in range(i, 4):
            field = phi.diff(coords[i])*phi.diff(coords[j])
            residual = ricci(i, j)-3*H**2*g[i, j]-field
            if (i, j) == (0, 1):
                zero(residual.subs({phi.diff(q): U, phi.diff(T): B*W})
                     - E/(q*A), "Ric_qT before imposing E=0")
            zero(residual.xreplace(red), f"Einstein {i},{j}")
    zero(wave(phi).xreplace(red), "scalar wave")
    # The conformal two-metric is q^2 times the q,T part of g.
    _, box2 = geometry(coords[:2], q**2*g[:2, :2], inv[:2, :2]/q**2)
    zero(box2(q).xreplace(flow)+q+3*J, "conformal two-dimensional Box q")


def double_null():
    x, z, theta, az = coords = sp.symbols("x z theta az", real=True)
    H = sp.Symbol("H", positive=True)
    q, omega, phi = [sp.Function(n)(x, z) for n in ("q", "omega", "phi")]
    # q^2 g_2 = -omega^2 dx dz.  The off-diagonal component is -omega^2/2.
    g = sp.diag(0, 0, 1, sp.sin(theta)**2)/q**2
    g[0, 1] = g[1, 0] = -omega**2/(2*q**2)
    inv = sp.diag(0, 0, 1, 1/sp.sin(theta)**2)*q**2
    inv[0, 1] = inv[1, 0] = -2*q**2/omega**2
    ricci, wave = geometry(coords, g, inv)
    A = 4*q.diff(x)*q.diff(z)/omega**2
    J = (A-H**2)/q
    zero(ricci(2, 2)-3*H**2/q**2
         - (q+3*J-4*q.diff(x, z)/omega**2)/q, "angular equation for q_xz")
    r, psi = 1/q, phi/q
    zero(wave(phi)+4*q**3/omega**2*(psi.diff(x, z)-r.diff(x, z)*psi/r),
         "wave equation for psi")
    # Near the spacelike edge t=0, q=t*m.  J=O(q) implies q_xz=O(q).
    # The expression on the right exposes cancellation of the 1/t term.
    t = -x-z
    m = sp.Function("scale")(x, z)
    r = 1/(t*m)
    zero(r.diff(x, z)/r-2/t**2-(t*m).diff(x, z)/(t*m)
         -2*m.diff(x)*m.diff(z)/m**2+2*m.diff(x, z)/m,
         "regular part of the reduced potential")


def expansions():
    q, H, B0, W0, W0T, P2, J2 = sp.symbols("q H B0 W0 W0T P2 J2")
    f0, f2, z2 = sp.symbols("f0 f2 z2")
    # Both Z=P=B*U and Z=J solve Z_q-2Z/q=f.  Absence of a q-linear
    # forcing removes the resonant q^2 log q term.  z2 remains free.
    Z = -f0*q+z2*q**2+f2*q**3
    zero(Z.diff(q)-2*Z/q-f0-f2*q**2, "indicial equation")
    zero((q**2*sp.log(q)).diff(q)-2*q*sp.log(q)-q, "resonant term")
    S0 = 1+H**2*W0**2/2
    A = H**2+q*Z.subs({f0: S0, z2: J2})
    P = Z.subs({f0: W0T, z2: P2})
    b = -W0**2*q**2/4
    phi = -W0T*q**2/(2*B0)+P2*q**3/(3*B0)
    zero(A.diff(q, 3).subs(q, 0)-6*J2, "boundary A_qqq")
    zero((B0*phi.diff(q)-P).series(q, 0, 3).removeO(), "boundary phi")
    zero(b.diff(q)+q*W0**2/2, "boundary b")
    zero(((A-H**2+q**2)/(2*q**3)).series(q, 0, 1).removeO()
         + H**2*W0**2/(4*q)-J2/2, "renormalized mass expansion")


if __name__ == "__main__":
    diagonal()
    double_null()
    expansions()
    print("OK: Einstein-scalar equations, constraint, null reduction and boundary coefficients")
