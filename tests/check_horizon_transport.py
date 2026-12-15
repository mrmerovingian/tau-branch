"""Exact spherical EKG identities directly from the metric, including charge.

Run python3 -B tests/check_horizon_transport.py with SymPy. Signature -+++,
8 pi G = 1, massless neutral scalar. The Maxwell normalization is
Ric_EM = 2 (F_ac F_b^c - g_ab F_cd F^cd/4), F_vr = Q b/r^2, Q constant.
All reductions divide only by b, r and angular chart factors, never by lambda.
"""
import sympy as sp


v, theta, azimuth, Q = sp.symbols('v theta azimuth Q', real=True)
r = sp.Symbol('r', positive=True)
coords = (v, r, theta, azimuth)
indices = range(4)
b = sp.Function('b', positive=True)(v, r)
lam, phi = [sp.Function(name)(v, r) for name in ('lambda', 'phi')]
g = sp.diag(-2*b*lam, 0, r**2, r**2*sp.sin(theta)**2)
g[0, 1] = g[1, 0] = b
inv = g.inv()
k = sp.Matrix([1, lam, 0, 0])


def D(f):
    return f.diff(v) + lam*f.diff(r)


def zero(expr):
    entries = expr if isinstance(expr, sp.MatrixBase) else (expr,)
    for value in entries:
        val = sp.cancel(value)
        if val != 0:
            val = sp.trigsimp(val)
        assert val == 0, val


def geometry():
    zero(g.det() + b**2*r**4*sp.sin(theta)**2)
    zero(k.dot(g*k))
    conn = {(a, i, j): sp.cancel(sum(inv[a, m]*(
        g[j, m].diff(coords[i]) + g[i, m].diff(coords[j])
        - g[i, j].diff(coords[m])) for m in indices)/2)
        for a in indices for i in indices for j in indices}
    traces = [sum(conn[a, a, i] for a in indices) for i in indices]
    ric = sp.Matrix(4, 4, lambda i, j: sp.trigsimp(sp.cancel(sum(
        conn[a, i, j].diff(coords[a]) - conn[a, i, a].diff(coords[j])
        + traces[a]*conn[a, i, j]
        - sum(conn[a, j, m]*conn[m, i, a] for m in indices)
        for a in indices))))
    wave = sp.cancel(sum(inv[i, j]*(
        phi.diff(coords[i], coords[j])
        - sum(conn[a, i, j]*phi.diff(coords[a]) for a in indices))
        for i in indices for j in indices))
    kappa = D(sp.log(b)) + lam.diff(r)
    for a in indices:
        accel = D(k[a]) + sum(conn[a, i, j]*k[i]*k[j] for i in indices for j in indices)
        zero(accel-kappa*k[a])
    zero(ric - ric.T)
    zero(ric[1, 1] - 2*b.diff(r)/(b*r))
    zero(ric[2, 2] - 1 + 2*(r*lam).diff(r)/b)
    zero(k.dot(ric*k) + 2*(D(lam)-kappa*lam)/r)
    Y = (r*phi).diff(r)
    zero(D(Y) + lam.diff(r)*Y - D(r*phi).diff(r))
    zero(b*r*wave/2 - D(r*phi).diff(r) + lam.diff(r)*phi)
    print('Metric, Ricci components, inaffinity and both scalar transports: OK')
    return ric, wave


def electric():
    field = sp.zeros(4)
    field[0, 1] = Q*b/r**2
    field[1, 0] = -field[0, 1]
    raised = inv*field*inv
    density = b*r**2*sp.sin(theta)
    for j in indices:
        zero(sum((density*raised[i, j]).diff(coords[i]) for i in indices))
    for i in indices:
        for j in indices:
            for m in indices:
                zero(field[i, j].diff(coords[m]) + field[j, m].diff(coords[i])
                     + field[m, i].diff(coords[j]))
    f2 = sum(field[i, j]*raised[i, j] for i in indices for j in indices)
    em = 2*(field*inv*field.T - g*f2/4)
    zero(em - sp.diag(-1, -1, 1, 1)*g*Q**2/r**4)
    zero(k.dot(em*k))
    zero((inv*em).trace())
    return em


def reductions(ric, wave):
    grad = sp.Matrix([phi.diff(y) for y in coords])
    E = (ric-grad*grad.T-electric()).applyfunc(sp.cancel)
    Err, Eang = E[1, 1], E[2, 2]
    ED = sp.cancel(k.dot(E*k))
    zero(Err - (2*b.diff(r)/b-r*phi.diff(r)**2)/r)
    zero(Eang - (1-Q**2/r**2-2*(r*lam).diff(r)/b))
    zero(E[0, 1] - ric[0, 1] + phi.diff(v)*phi.diff(r) - Q**2*b/r**4)
    zero(E[3, 3] - sp.sin(theta)**2*Eang)
    zero(E[:2, 2:])

    # Off shell: these are identities, not replacements of field equations.
    # If Err=Eang=wave=0 the first forces E_vr=0, and the second propagates
    # E(D,D)=0 radially from any chosen r>0, including a characteristic.
    zero(D(Err)+(2*lam.diff(r)+4*lam/r)*Err+2*E[0, 1]/r
         - b*Eang.diff(r)/r**2 + b*wave*phi.diff(r))
    zero((r**2*ED).diff(r) - (r**2*lam**2*Err).diff(r)
         - r**2*lam*Err.diff(v) - b*Eang.diff(v) + b*r**2*wave*phi.diff(v))
    zero(E[0, 0] - ED + 2*lam*E[0, 1] + lam**2*Err)

    m = r*(1-2*lam/b)/2 + Q**2/(2*r)
    zero(m.diff(r)-r**2*(2*lam/b)*phi.diff(r)**2/4
         - Eang/2 - r**2*lam*Err/(2*b))
    zero(D(m)-r**2*D(phi)**2/(2*b) - lam*Eang/2 - r**2*ED/(2*b))
    print('Maxwell normalization, both constraint identities and mass fluxes: OK')
    return ED


def horizon(ED):
    # Pull back to r=h(v) with h'=lambda, b_H=1 and E_theta,theta=0.
    h = sp.Function('h', positive=True)(v)
    psi = sp.Function('phi_H')(v)
    slope = h.diff(v)
    radial = (1-Q**2/h**2-2*slope)/(2*h)
    # b_H is constant along the curve; transverse derivatives are free jets.
    br, phir = sp.symbols('b_r_H phi_r_H')
    rules = {r: h, lam: slope, b: sp.S.One, lam.diff(r): radial,
             lam.diff(v): h.diff(v, 2)-slope*radial,
             b.diff(r): br, b.diff(v): -slope*br,
             phi.diff(r): phir, phi.diff(v): psi.diff(v)-slope*phir}
    zero((D(sp.log(b))+lam.diff(r)).xreplace(rules)-radial)
    residual = -h**2*ED.xreplace(rules)/2
    charge = (h*slope).diff(v) - (1-Q**2/h**2)*slope/2 + h**2*psi.diff(v)**2/2
    zero(residual-charge)
    zero(residual.subs(Q, 0) - (h*slope).diff(v) + h*slope/(2*h)
         - h**2*psi.diff(v)**2/2)
    print('Null boundary equation in gauge b_H=1, charged and uncharged: OK')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run without -O.')
    horizon(reductions(*geometry()))
