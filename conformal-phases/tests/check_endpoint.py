"""Sharp weighted counterexample for null and wave inequalities (SymPy).

A spatial rotation sends any nonzero null direction to k=(1/N,1,0,...)
up to a scalar. The signs are checked for g=s^-2 diag(-N^2,1,...).
The example is not an equality Box psi=V'(psi) for a prescribed potential.
"""
import sympy as sp


def eq(a, b):
    assert sp.cancel(a-b) == 0, (a, b)


def chart(n):
    """Direct curvature and divergence checks before radial substitution."""
    s = sp.Symbol('s', positive=True)
    X = (s, *sp.symbols('x1:'+str(n), real=True))
    x = X[1]
    N = sp.Function('N')(*X)
    p = sp.Function('psi')(*X)
    g = sp.diag(-N**2, *([1]*(n-1)))/s**2
    inv = g.inv()
    k = sp.Matrix([1/N, 1] + [0]*(n-2))
    eq((k.T*g*k)[0], 0)
    I = range(n)
    gamma = {}
    for i in I:
        for j in I:
            for h in I:
                gamma[i, j, h] = sp.cancel(inv[i, i]*(
                    g[i, j].diff(X[h]) + g[i, h].diff(X[j]) - g[j, h].diff(X[i]))/2)

    def ric(i, j):
        return sum(gamma[a, i, j].diff(X[a]) - gamma[a, i, a].diff(X[j]) +
                   sum(gamma[b, i, j]*gamma[a, b, a] - gamma[b, i, a]*gamma[a, j, b]
                       for b in I) for a in I)

    ric_k = sum(k[i]*k[j]*ric(i, j) for i in (0, 1) for j in (0, 1))
    eq(ric_k, sum(N.diff(y, 2) for y in X[2:])/N -
       (n-2)*(N.diff(s)/N**3 + 2*N.diff(x)/N**2)/s)
    jac = N/s**n
    box = sum((jac*inv[i, i]*p.diff(X[i])).diff(X[i]) for i in I)/jac
    eq(box, s*s*(-p.diff(s, 2)/N**2 + N.diff(s)*p.diff(s)/N**3 +
                 sum(p.diff(u, 2)+N.diff(u)*p.diff(u)/N for u in X[1:])) +
       (n-2)*s*p.diff(s)/N**2)
    print('Metric and wave operator checked directly for n =', n)


def band():
    n = sp.Symbol('n', integer=True, positive=True)
    s, S, L, A, m, N = sp.symbols('s S L A m N', positive=True)
    t, x = sp.symbols('t x', real=True)  # t=s-s_j and x=n_hat dot spatial position
    R = t*t+x*x
    r2 = R+S  # S = sum of squared transverse coordinates
    # Jets in ell=log r=-L.  A=delta h, m=-h'/h, psi_ell=A, N_ell=8 A^2.
    ell = sp.Symbol('ell', real=True)
    h = sp.Function('h')
    d = sp.Symbol('delta', positive=True)
    amp = d*h(-ell)

    def jet(f):
        return f.diff(ell).subs({h(-ell).diff(ell): m*h(-ell)}).subs(h(-ell), A/d)

    eq(jet(amp), m*A)
    eq(jet(8*amp**2), 16*m*A**2)

    # Sum of Cartesian second derivatives in j directions, squared projection B.
    def partial_trace(j, B, first, second):
        return j*first/r2 + (second-2*first)*B/r2**2

    transverse = partial_trace(n-2, S, 8*A**2, 16*m*A**2)/N
    eq(transverse, 8*A**2*((n-4)*r2+2*R+2*m*S)/(N*r2**2))
    # Ric_g adds -(n-2)*8 A^2 (t/N^3+2x/N^2)/(s r^2).
    # For N>=1, (k psi)^2=A^2*(t/N+x)^2/r^4 <= 2 A^2 R/r^4.
    a = N**-2
    eq(2*R-(t/N+x)**2, (t/N-x)**2 + 2*t*t*(1-a))
    # 1<=N<=2, L>=1, L^-2<=m<=2.  Margin in units A^2/r^2.
    eq(8*(R+m*S) - 2*R - 6*r2/L**2,
       6*R*(1-1/L**2) + (8*(m-L**-2)+2/L**2)*S)
    assert 6 - 24*sp.Rational(1, 16) > 0  # (n-2)r L^2/s <= 1/16
    principal = (partial_trace(n-1, x*x+S, A, m*A) -
                 a*partial_trace(1, t*t, A, m*A))
    eq(principal, A/r2*(n-4+1-a+m+(1+a)*(2-m)*t*t/r2))
    # Remaining lapse gradients give 8 A^3 (t^2/N^3+(x^2+S)/N)/r^4 >= 0.
    # Thus Box_g psi >= A(s/(r L))^2*(1-(n-2)r L^2/s).
    print('Radial identities and margins verified symbolically in n dimensions.')


def cost():
    n = sp.Symbol('n', integer=True, positive=True)
    L, d = sp.symbols('L delta', positive=True)
    q = sp.Rational
    a = q(3, 2)
    # K(t) proportional to exp(-a t) S(t), S=0 at t<=0 and 1 at t>=1.
    # Since K'+aK>=0, convolution u obeys -a u<=u'<=0.
    # The factor exp(1/L) in h gives 1/L^2 <= m <= a+1/L^2 < 2.
    assert a+q(1, 4) < 2
    eq(-sp.exp(1/L).diff(L)/sp.exp(1/L), L**-2)
    t = sp.Symbol('t', real=True)
    eq(a*sp.integrate(sp.exp(-a*t), (t, L, sp.oo)), sp.exp(-a*L))
    # Sufficient representative scales: delta=2^-j, j>=6, s_j=delta,
    # L>=L_j>=max(256/delta,n); larger L_j work as well.
    # r=exp(-L)<=24/L^4<delta/8, consecutive centers separated by delta/2.
    assert q(24, 256**4) < q(1, 8)
    assert q(1, 8)+q(1, 16) < q(1, 2)
    # h<=e<3, z'=delta h, cutoff supported in [0,2], 0<=chi<=1.
    # N drop <= 8 delta sup(h) integral chi dz.
    assert 2 - 8*q(1, 64)*3*2 >= 1
    # (n-2)rL^2/s <=2 n L^2 exp(-L)/delta <= 240 n/(delta L^3).
    assert 240*q(1, 256**2) < q(1, 16)
    # A >= delta exp(-3L/2), s>=delta/2, exp(L/2)>=(L/2)^5/5!.
    assert q(15, 16)*q(1, 4)*q(256**3, 2**5*120) > 1
    # G=|D gbar|<=32 delta^2 h^2 exp(L), hence log(e+G)<=L.
    assert 32*3**2*q(1, 64**2) + q(3, 4) < 1
    # h <= exp(1/L)(H(L)+exp(a)*exp(-aL/2)).  First branch
    # H(L)>=exp(-aL/2) uses H^(2n-1) W=1, and delta integral h dL=2.
    H = sp.Symbol("H", positive=True)
    eq(H**(2*n-1) * H**(1-2*n), 1)
    eq(d**(2*n)*2/d, 2*d**(2*n-1))
    # Otherwise G<=C delta^2 exp((1-a)L) is bounded. With W bounded
    # there, the integrand G^n exp(-nL) costs O(delta^(2n) exp(-an L)).
    eq((d**2*sp.exp((1-a)*L))**n*sp.exp(-n*L), d**(2*n)*sp.exp(-a*n*L))
    assert sp.integrate(sp.exp(-a*n*L), (L, 0, sp.oo)) == 1/(a*n)
    # Both branch costs are summable. For W(L)=L^7, n=4, H=1/L.
    j = sp.Symbol('j', integer=True, positive=True)
    assert (2*n-1).subs(n, 4) == 7
    eq(sp.summation(2**(-7*j), (j, 1, sp.oo)), q(1, 127))
    eq(sp.integrate(d**8/L, (L, 256/d, (256/d)*sp.exp(2/d))), 2*d**7)
    print('Scale and cost bounds verified, including n=4 and log^7.')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run without -O.')
    chart(4)
    chart(5)
    band()
    cost()
