"""Exact checks for the planar Einstein–Klein–Gordon example (8 pi G=1).

The Cartesian connection is computed from the metric. Use c=t/rho, u=x/rho
only to simplify expressions; reduction modulo c**2+u**2-1 never divides by u.
In particular the Klein–Gordon identity also covers the regular axis x=0.
"""
import sympy as sp


Q = sp.Rational
rho = sp.Symbol('rho', positive=True)
c, u = sp.symbols('c u', real=True)
L = (2 + 2*c**2)/3 - 3*c
F = rho*L
V = (2*L*(1-c**2)*(2*c**2-1)
     + 3*((2*c-2*c**3/3-3)**2 - Q(4, 9)*(1-c**2)**3))
indices = range(4)


def D(i, f):
    """Cartesian derivatives in (t,x,y,Z), with rho>0 and L>0."""
    if i > 1:
        return sp.S.Zero
    angular = (c*sp.diff(f, u) - u*sp.diff(f, c))/rho
    radial = sp.diff(f, rho)
    return c*radial-u*angular if i == 0 else u*radial+c*angular


def zero(expr):
    top = sp.together(expr).as_numer_denom()[0]
    remainder = sp.rem(top, u**2+c**2-1, u)
    assert sp.simplify(remainder) == 0, remainder


def field_equations():
    # Hessian of the defining function in the flat Cartesian coordinates.
    dtheta = (-u/rho, c/rho, 0, 0)
    for i in indices:
        for j in indices:
            zero(D(i, D(j, F)) - 2*rho*u**2*dtheta[i]*dtheta[j])
    g = sp.diag(-1, 1, 1, 1)/F**2
    inv = sp.diag(-1, 1, 1, 1)*F**2
    conn = {(a, i, j): sp.cancel(inv[a, a]*(D(i, g[a, j]) + D(j, g[a, i])
                                            - D(a, g[i, j]))/2)
            for a in indices for i in indices for j in indices}
    dpsi = [2*D(i, c)/sp.sqrt(L) for i in indices]
    wave = 0
    for i in indices:
        wave += inv[i, i]*(D(i, dpsi[i]) - sum(conn[k, i, i]*dpsi[k] for k in indices))
        for j in indices:
            ric = sum(D(k, conn[k, i, j]) - D(j, conn[k, i, k])
                      + sum(conn[k, k, l]*conn[l, i, j] - conn[k, j, l]*conn[l, i, k]
                            for l in indices) for k in indices)
            zero(ric - dpsi[i]*dpsi[j] - V*g[i, j])
    # Compute the wave equation separately, without invoking Bianchi.
    zero(wave - sp.sqrt(L)*V.diff(c)/2)


def scalar_limits():
    edge = (9-sp.sqrt(65))/4
    assert 0 < edge < Q(1, 4)
    assert sp.simplify(L.subs(c, edge)) == 0
    assert L.diff(c).subs(c, 1) < 0 and L.diff(c, 2) > 0
    # L is decreasing on [-1,1]. Both x signs approach the same simple root.
    # h=(psi_infinity-psi)/sqrt(6) and c(h) invert the defining integral.
    h = sp.Symbol('h', real=True)
    c_h = (9-sp.sqrt(65)*sp.cosh(h))/4
    psi_inf = sp.sqrt(6)*sp.acosh(13/sp.sqrt(65))
    assert sp.simplify(c_h.subs(h, psi_inf/sp.sqrt(6))) == -1
    assert c_h.subs(h, 0) == edge
    assert sp.trigsimp(sp.expand(4*c_h.diff(h)**2/6-L.subs(c, c_h))) == 0
    potential = V.subs(c, c_h)
    v_inf = (105625 - 13065*sp.sqrt(65))/16
    assert sp.simplify(potential.subs(h, 0)-v_inf) == 0
    assert potential.diff(h).subs(h, 0) == 0
    assert sp.simplify(potential.diff(h, 2).subs(h, 0)/6-5*v_inf/12) == 0
    assert V.subs(c, -1) == Q(169, 3)
    dv_axis = -potential.diff(h).subs(h, psi_inf/sp.sqrt(6))/sp.sqrt(6)
    assert sp.simplify(dv_axis-26*sp.sqrt(39)/9) == 0
    print('psi_inf =', psi_inf, ' V_inf =', v_inf, ' Vpp_inf = 5 V_inf/12')


def boundary():
    ft = 2*c-2*c**3/3-3
    fx = 2*u**3/3
    zero(D(0, F)-ft)
    zero(D(1, F)-fx)
    # -13/3 <= F_t < -5/2 throughout c in [-1,edge), |F_x| <= 2/3.
    assert sp.expand(ft.diff(c)-2*(1-c**2)) == 0
    assert ft.subs(c, -1) == -Q(13, 3) and ft.subs(c, Q(1, 4)) < -Q(5, 2)
    assert sp.expand(fx-Q(2, 3)*u**3) == 0
    assert L.subs(c, -1) == Q(13, 3)
    # |1-c^2|, |2c^2-1| <= 1, hence the following lower bound on V.
    zero(V - 2*L*(1-c**2)*(2*c**2-1) - 3*(ft**2-fx**2))
    lower = 3*(Q(5, 2)**2-Q(2, 3)**2)-2*L.subs(c, -1)
    assert lower == Q(35, 4) and lower > 0
    # s=F, dt=(ds-F_x dx)/F_t. The metric and inverse are uniformly bounded.
    change = sp.eye(4)
    change[0, 0], change[0, 1] = 1/ft, -fx/ft
    bar = change.T*sp.diag(-1, 1, 1, 1)*change
    zero(bar.det()+1/ft**2)
    zero(bar.inv()[0, 0] + ft**2 - fx**2)
    # s,x derivatives of any component are smooth angular factors / rho.
    # d_s bar_ss has a strictly positive factor on an open cone around c=0.
    ds = D(0, bar[0, 0])/ft
    zero(ds - 4*u**4/(rho*ft**4))
    assert sp.simplify((rho*ds).subs({c: 0, u: 1})) == Q(4, 81)
    # ds dx = |F_t| rho d(rho) d(theta); y,Z are spectators.
    # A dyadic annulus therefore costs a constant times 2^(-j*(2-p)).
    p = sp.Symbol('p', real=True)
    assert sp.solve_univariate_inequality(2-p > 0, p) == (p < 2)
    print('V >= 35/4 on the attained range. Local gradient integrability: 1 <= p < 2.')


if __name__ == '__main__':
    field_equations()
    scalar_limits()
    boundary()
    print('OK: all 16 Einstein components, scalar equation, axis and both faces.')
