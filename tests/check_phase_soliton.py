"""Exact Einstein--scalar checks for a regular centre and one expanding end.

Run python3 -B tests/check_phase_soliton.py with SymPy. Signature -+++,
8*pi*G=1, V includes the constant term. Use 0<a<1, H>0 and the branch
psi'(z)>0 for z>0. The sign of V'(psi_0) reverses on the opposite branch.

Ricci and Box are computed in an outgoing horizon-regular chart. The
endpoint checks use analytic jets in z^2 at the centre and u=1/z at
infinity. These give local inverses for the potential, not a claim of
analytic extension to arbitrary real field values.
"""

import sympy as sp


t, z, y, az, u = sp.symbols("t z y az u", real=True)
a, H = sp.symbols("a H", positive=True)
beta = 1-a
A, r, B, psi = [sp.Function(k)(z) for k in ("A", "r", "B", "psi")]


def zero(expr):
    reduced = sp.cancel(expr)
    assert reduced == 0, reduced


def jet(expr, coord, order):
    return sp.expand(expr.series(coord, 0, order).removeO())


def potential(lapse, radius):
    return -(lapse.diff(z)*radius**2).diff(z)/(2*radius**2)


def field_equations():
    # dt_static=dt+dz/A and y=cos(theta) give a rational metric. In
    # particular, the verification does not cancel a zero of A at a horizon.
    coords = (t, z, y, az)
    indices = range(4)
    g = sp.diag(-A, 0, r**2/(1-y**2), r**2*(1-y**2))
    g[0, 1] = g[1, 0] = -1
    zero(g.det()+r**4)
    inv = g.inv()
    gamma = {(k, i, j): sp.cancel(sum(inv[k, m] * (
        g[m, i].diff(coords[j]) + g[m, j].diff(coords[i])
        - g[i, j].diff(coords[m])) for m in indices)/2)
        for i in indices for j in indices for k in indices}
    trace = [sum(gamma[k, k, i] for k in indices) for i in indices]

    # r^4 B'=-2z, A=r^2 B. Make every replacement algebraically.
    bp = -2*z/r**4
    derivatives = {B.diff(z, n): bp.diff(z, n-1) for n in range(1, 4)}
    def reduce_ode(expr):
        return expr.subs(A, r**2*B).doit().xreplace(derivatives)

    P = -2*r.diff(z, 2)/r  # psi'^2
    V = potential(A, r)
    for i in indices:
        for j in range(i, 4):
            ric = sum(gamma[k, i, j].diff(coords[k]) + trace[k]*gamma[k, i, j]
                      - sum(gamma[k, i, m]*gamma[m, j, k] for m in indices)
                      for k in indices) - trace[i].diff(coords[j])
            matter = P if i == j == 1 else 0
            zero(reduce_ode(ric - matter - V*g[i, j]))

    box = sum(inv[i, j]*(psi.diff(coords[i], coords[j])
                         - sum(gamma[k, i, j]*psi.diff(coords[k]) for k in indices))
              for i in indices for j in indices)
    zero(box - (r**2*A*psi.diff(z)).diff(z)/r**2)
    # Multiply the scalar equation by psi': psi' Box(psi) = dV/dz.
    # This is an independent check of the sign and normalization of V.
    product = sp.expand(box*psi.diff(z))
    product = product.subs(psi.diff(z, 2)*psi.diff(z), P.diff(z)/2)
    product = product.subs(psi.diff(z)**2, P)
    zero(reduce_ode(product - V.diff(z)))
    zh, rh = sp.symbols("z_h r_h", positive=True)
    slope = reduce_ode(A.diff(z)).subs({B: 0, r: rh, z: zh})
    zero(slope + 2*zh/rh**2)
    print("Ricci (10 components), scalar equation and simple horizon verified.")


def centre():
    radius = a*z + beta*(3*sp.atan(z)-z/(1+z**2))/2
    zero(radius.diff(z) - a - beta*(1+2*z**2)/(1+z**2)**2)
    zero(radius.diff(z, 2) + 4*beta*z**3/(1+z**2)**3)
    rp = jet(radius, z, 8)
    zero(rp - z + beta*z**5/5 - 2*beta*z**7/7)
    # Absence of a z^-1 term in B' excludes a logarithm. Oddness of r
    # makes all remaining terms after -2/z^3 analytic odd powers.
    bp = jet(-2*z/rp**4, z, 3)
    zero(bp + 2/z**3 + 8*beta*z/5)
    b0 = sp.Symbol("B_0", real=True)
    lapse = jet(rp**2*(b0 + sp.integrate(bp, z)), z, 6)
    zero(lapse - 1 - b0*z**2 + 6*beta*z**4/5)
    v = jet(potential(lapse, rp), z, 4)
    zero(v + 3*b0 - 12*beta*z**2)
    # psi'(z)=z*sqrt(8 beta/[(1+z^2)^3 (r/z)]), with the positive root.
    # The inverse function theorem applies to psi as a function of z^2.
    p2 = jet(-2*rp.diff(z, 2)/rp, z, 4)
    zero(p2 - 8*beta*z**2)
    slope = sp.sqrt(2*beta)  # d psi / d(z^2) at zero
    zero(v.coeff(z, 2)/slope - 6*slope)
    zero(jet((lapse*rp**2*2*slope*z).diff(z)/rp**2, z, 1) - 6*slope)
    print("Centre: V0=-3 B0, V'(psi0)=6 sqrt(2(1-a)).")


def infinity():
    # R(u)=u*r(1/u), using atan(1/u)=pi/2-atan(u) for u>0.
    R = a + beta*u*(3*(sp.pi/2-sp.atan(u))-u/(1+u**2))/2
    zero(R-u*R.diff(u) - a - beta*(u**4+2*u**2)/(1+u**2)**2)
    radial = jet(R, u, 4)
    zero(radial - a - 3*sp.pi*beta*u/4 + 2*beta*u**2)
    # dB/du=2u/R^4. C=u^2 A=R^2 B. Keep enough terms to evaluate V to u^2.
    b = -H**2 + sp.integrate(jet(2*u/radial**4, u, 2), u)
    zero(b + H**2 - u**2/a**4)
    C = jet(radial**2*b, u, 3)
    def dz(expr):
        return -u**2*expr.diff(u)
    radius = radial/u
    v = jet(-dz(dz(C/u**2)*radius**2)/(2*radius**2), u, 3)
    zero(v - 3*a**2*H**2 - 8*a*beta*H**2*u**2)
    # (d psi/du)^2 = -2 r''/(r u^4), nonzero at u=0. Since V_u=0,
    # the second derivative in the field is V_uu divided by psi_u^2.
    zero(-2*dz(dz(R/u))/(R/u)/u**4 - 8*beta/(R*(1+u**2)**3))
    slope2 = 8*beta/a
    zero(v.diff(u).subs(u, 0))
    zero(v.diff(u, 2).subs(u, 0)/slope2 - 2*a**2*H**2)
    print("Infinity: V=3 a^2 H^2, V'=0, V''=2 a^2 H^2.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O.")
    field_equations()
    centre()
    infinity()
