"""Independent identity checks for notes/cosmic-edge.md. Run with Python -B.

Requires SymPy and NumPy. The last check evaluates a manufactured, oscillatory
inhomogeneous problem by quadrature. None of the checks solves nonlinear EKG.
"""
import numpy as np
import sympy as sp


x, y, z, w, t, Z = sp.symbols("x y z w t Z", positive=True)


def zero(expr):
    assert sp.cancel(expr) == 0, expr


def static_point():
    """Differentiate before specializing to the static sphere, in physical units."""
    R, m, lam, nu, kap, r = sp.symbols("R m Lambda nu kappa r")
    F = 1 - 2*m/r - lam*r**2/3
    # psi_uv = (r_uv/r) psi, with nu_v = nu kappa F_r at fixed m.
    k = -nu*kap*sp.diff(F, r)/r
    zero(k + 2*nu*kap*(m/r**3-lam/3))
    edge = {m: lam*R**3/3, r: R, nu: -sp.Rational(1, 2),
            kap: 1/(2*(1-lam*R**2))}
    zero(F.subs(edge) - (1-lam*R**2))
    zero(k.subs(edge))
    # m_x=m_t=0 on the vacuum edge. The first derivatives of nu and
    # kappa drop out there. Both radial derivatives r_x and r_t are -1/2.
    for var in (nu, kap):
        zero(sp.diff(k, var).subs(edge))
    c = lam/(4*R*(1-lam*R**2))
    zero(-sp.diff(k, r).subs(edge)/2 - c)


def cauchy_triangle():
    c, B = sp.symbols("c B", positive=True)
    # Mixed Green identity, including the orientation of the spacelike side.
    p = sp.Function("p")(z, t)
    r = sp.Function("r")(z, t)
    zero(sp.diff(p*r.diff(t), z) - sp.diff(r*p.diff(z), t)
         - p*r.diff(z, t) + r*p.diff(z, t))

    # R_zt=k R with R(x,t)=R(z,0)=1. For the linear jet k=c(z+t),
    # the first nonconstant iterate has degree three. One more iteration
    # checks the absence of lower order terms in the trace kernel.
    k = c*(z+t)
    r1 = 1 - sp.integrate(sp.integrate(k, (t, 0, t)), (z, z, x))
    zero(r1.diff(z, t) - k)
    zero(r1.subs(z, x) - 1)
    zero(r1.subs(t, 0) - 1)
    K = -sp.integrate(k, (z, t, x))
    K1 = -sp.integrate(k*r1, (z, t, x))
    zero(r1.diff(t).subs(z, t) - K)
    zero(K1.subs(t, x))
    zero(K1.diff(t).subs(t, x) - 2*c*x)
    zero(K.diff(t, 2) - 3*c)
    assert {sum(i) for i, _ in sp.Poly(K1-K, x, t).terms()} == {5}

    for n in range(6, 11):
        # Direct simplex integral with psi_x(x,x)=0, independent of K.
        trace = -sp.integrate(sp.integrate(k*t**n, (t, 0, z)), (z, 0, x))
        zero(trace - sp.integrate(K*t**n, (t, 0, x)))
        H = sp.integrate((x-t)*t**n, (t, 0, x))
        P = sp.integrate((x-t)**2*t**n/2, (t, 0, x))
        Q = sp.integrate((x-t)**3*t**n/6, (t, 0, x))
        zero(trace + c*(2*x*H-3*P))
        limit = 2*B*sp.integrate(trace, (x, 0, x))
        zero(limit + 2*B*c*(2*x*P-5*Q))
        zero(limit + 2*B*c*(2*n+3)*x**(n+4)
             / ((n+1)*(n+2)*(n+3)*(n+4)))


def future_kernel():
    d, s, a, b = z-x, w-y, x-y, w-z
    # q=1/r=d times a smooth positive factor. No choice of B(x) required.
    factor = sp.Function("factor")(x, z)
    q = d*factor
    zero(q*sp.diff(1/q, x, z) + 2/d**2 - sp.diff(q, x, z)/q
         + 2*sp.diff(sp.log(factor), x, z))
    R = 1 + 2*a*b/(d*s)
    zero(sp.diff(R, y, w) + 2*R/s**2)
    zero(sp.diff(R, x, z) + 2*R/d**2)
    zero(R.subs(y, x)-1)
    zero(R.subs(w, z)-1)
    # The normalized kernel and its complement are nonnegative.
    N = d*R/s
    zero(N - d/s - 2*a*b/s**2)
    zero(1-N - (d*(a+b) + a**2 + b**2)/s**2)
    zero(sp.diff(s*N, y) + 2*b*(d+b)/s**2)
    zero((s*N).subs(y, x) - d)
    # Integrate d R h' by parts on the incoming face w=Z.
    face = sp.cancel(d*R.subs(w, Z))
    zero(sp.diff(face, y) + 2*(Z-z)*(Z-x)/(Z-y)**2)
    zero(-sp.diff(face, y).subs({y: x, z: x}, simultaneous=True)-2)
    zero(sp.diff(face, y, 2) + 4*(Z-z)*(Z-x)/(Z-y)**3)


def oscillatory_example():
    """Direct 2D quadrature of the Green formula, including the corner z=x."""
    X, top = 0.73, 1.4

    def free(u):
        return u**7*np.cos(31*u)

    def free_prime(u):
        return u**6*(7*np.cos(31*u)-31*u*np.sin(31*u))

    def source(u):
        return u**6*np.sin(37*u)

    def source_prime(u):
        return u**5*(6*np.sin(37*u)+37*u*np.cos(37*u))

    def value(u, v):
        # U=(v-u)psi. The manufactured source is (v-u)Lpsi
        # = (v-u)source'(u)+2 source(u), L=partial_uv+2/(v-u)^2.
        return free(u) + (v-u)*free_prime(u)/2 + (v-u)**2*source(u)

    def h(u):
        return value(u, top)/(top-u)

    def estimate(order, lower):
        grid, weight = np.polynomial.legendre.leggauss(order)
        grid, weight = (grid+1)/2, weight/2
        delta = lower-X
        homogeneous = (delta*h(X) + 2*(top-lower)*(top-X)*X
                       * np.sum(weight*h(X*grid)/(top-X*grid)**2))
        # Split the unit square across its diagonal and map the corner
        # (X,lower) to one edge of the integration square (Duffy map).
        u, v = grid[:, None], grid[None, :]
        total = 0.
        for a, b in ((X*u, (top-lower)*u*v), (X*u*v, (top-lower)*u)):
            s = delta+a+b
            normalized = delta/s + 2*a*b/s**2
            forcing = s*source_prime(X-a)+2*source(X-a)
            total += np.sum(weight[:, None]*weight[None, :]*u*normalized*forcing)
        return homogeneous - X*(top-lower)*total

    errors = [abs(estimate(n, lo)-value(X, lo))
              for n in (48, 80) for lo in (1.1, 0.81, X)]
    assert max(errors) < 2.e-12, errors
    return max(errors)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O")
    static_point()
    cauchy_triangle()
    future_kernel()
    error = oscillatory_example()
    print("cosmic edge: k, K, R, normalized Green identity and n=6..10 OK")
    print(f"Oscillatory quadrature, max absolute difference {error:.3g}")
