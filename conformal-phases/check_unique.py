"""Exact algebraic certificate for unique.ru.md.

Run with python -B check_unique.py and SymPy. No external data, floating
point comparisons or interval sampling are used. Integral positivity,
Leibniz' rule, comparison of ODE solutions and the endpoint argument are
explained in the accompanying proof. This is not a proof assistant.
"""

from sympy import (
    Poly, QQ, Rational as R, cancel, diff, expand, integrate, log, simplify, symbols,
)


def require(condition, label):
    if not condition:
        raise ArithmeticError(label)


def same(left, right, label):
    residual = cancel(left - right)
    if residual != 0:
        residual = simplify(residual)
    require(residual == 0, (label, residual))


def polynomial_box(expr, box, degrees, zeros, minimum, name):
    """Substitute v=(l+r*x)/(1+x) in each variable, clearing denominators."""
    variables = [v for v, _, _ in box]
    src = Poly(cancel(expr), *variables, domain=QQ)
    require(src.degree_list() == degrees, (name, src.degree_list()))
    dest = 0
    for powers, coefficient in src.terms():
        term = coefficient
        for (v, left, right), d, power in zip(box, degrees, powers):
            term *= (left + right*v)**power * (1+v)**(d-power)
        dest += term
    cert = Poly(expand(dest), *variables, domain=QQ)
    count = 1
    for d in degrees:
        count *= d+1
    coefficients = cert.coeffs()
    require(len(coefficients) == count-zeros, (name, "unexpected zero count"))
    require(min(coefficients) == minimum and minimum > 0, (name, min(coefficients)))
    if zeros:
        require(len(box) == 1 and cert.nth(0) == cert.nth(1) == 0,
                (name, "zeros must be at the lower endpoint"))
    print(name, "positive coefficients", len(coefficients), "minimum", minimum)


def kernel():
    x, s = symbols("x s", nonnegative=True)
    # s = sin(theta)^2. Its derivative times sin(theta) cos(theta) is 2s(1-s).
    g = (1+x*s)**(-R(1, 2))
    oper = x*(1+x)*diff(g, x, 2)+(1+2*x)*diff(g, x)+g/4
    f = (1+x*s)**(-R(3, 2))
    same(4*oper, (1-2*s)*f+2*s*(1-s)*diff(f, s), "integrand ODE")
    same(-diff(g, x), s*g/(2*(1+x*s)), "G is strictly decreasing")
    # Integrate the derivative of sin(theta)^(2j-1) cos(theta) for j=1,2.
    moments = [R(1)]
    for j in (1, 2):
        derivative = (1-2*s)*s**(j-1) + 2*s*(1-s)*diff(s**(j-1), s)
        same(derivative, (2*j-1)*s**(j-1) - 2*j*s**j, "sine moments")
        moments.append(moments[-1]*R(2*j-1, 2*j))
    values = []
    for j in range(3):
        term = Poly(diff(g, x, j).subs(x, 0), s)
        values.append(sum(term.nth(i)*moments[i] for i in range(3)))
    require(values == [1, -R(1, 4), R(9, 32)], values)

    u, v, w = symbols("G G1 G2")
    elasticity = -4*(1+x)*v/u
    der = diff(elasticity, x)+diff(elasticity, u)*v+diff(elasticity, v)*w
    at_zero = {x: 0, u: values[0], v: values[1], w: values[2]}
    same(elasticity.subs(at_zero), 1, "zeta(0)")
    same(der.subs(at_zero), R(1, 8), "zeta'(0)")

    z, zp = symbols("zeta dzeta")
    def rhs(y):
        return 1-y+x*y**2/(4*(1+x))

    same((x*der).subs(w, (-(1+2*x)*v-u/4)/(x*(1+x))),
         rhs(elasticity), "Riccati identity")
    second = diff(rhs(z), x)+diff(rhs(z), z)*zp-zp
    same(second.subs(zp, 0), z**2/(4*(1+x)**2), "first zero of zeta'")
    upper = 1+x/(8+x)
    residual = 9*x**2/((1+x)*(8+x)**2)
    same(x*diff(upper, x)-rhs(upper), residual, "upper comparison")
    same(upper-z+x*diff(upper, x)-rhs(z),
         residual+(upper+z)*x*(upper-z)/(4*(1+x)), "integrating factor ODE")
    same(R(10, 9)-upper, 8*(1-x)/(9*(8+x)), "upper for x<=1")


a, t, z = symbols("a t z", positive=True)
h = 1-a
C = 1-t-a
D = 1-t
T0 = a*C/t
phi = z*C/(t*(h+z))


def derivative_identities():
    same(h, t+C, "definition of h")
    same(1-C, t+a, "1-C is positive")
    same(1+phi, h*(t+z)/(t*(h+z)), "1+phi")
    same(1+T0, h*(1-C)/t, "1+T")
    same(phi.subs(z, a), T0, "boundary argument")
    same(diff(phi, z), C*h/(t*(h+z)**2), "monotone left argument")
    same(T0-phi, C*h*(a-z)/(t*(h+z)), "phi <= T")
    same(-diff(phi, a)/(1+phi), z/(h*(h+z)), "local logarithmic derivative")
    same(-diff(T0, a)/(1+T0), a/h-C/(1-C), "endpoint logarithmic derivative")
    same((1+T0)/(1+phi)-1, C*(a-z)/(t+z), "ratio of arguments")

    # U=zeta(phi), V=zeta(T), K=zeta'(phi). 0<U<=V, K>=0.
    U, V, K = symbols("U V K", positive=True)
    b = U*z/(h*(h+z))
    same(-U*diff(phi, a)/(1+phi), b, "chain rule for P(phi)")
    db = diff(b, a)+diff(b, U)*K*diff(phi, a)
    deficit = b*(2/h+(V-1)*a/h) - (b**2+db)
    same(deficit, -K*diff(phi, a)*z/(h*(h+z))
         + b*((V-U)*z/(h*(h+z))+(V-1)*(a-z)/(h+z)),
         "three nonnegative terms in b comparison")
    same(-diff(phi, a), z*(t+z)/(t*(h+z)**2), "phi decreases with a")
    same((2/h+(V-1)*a/h)-V*(a/h-C/(1-C)), (2-a)/h+V*C/(1-C),
         "coefficient in k' bound")
    same(b.subs({z: a, U: V}), V*a/h, "endpoint b")
    qd = V*(a/h-C/(1-C))
    same(-V*diff(T0, a)/(1+T0), qd, "chain rule for Q")
    same(b*(2/h+(V-1)*a/h-qd), b*((2-a)/h+V*C/(1-C)),
         "coefficient after quotient rule")
    same(R(10, 9)*a/h-V*a/h, (R(10, 9)-V)*a/h, "endpoint coefficient gap")
    same(R(10, 9)*C/(1-C)-V*C/(1-C), (R(10, 9)-V)*C/(1-C),
         "integral coefficient gap")
    ratio = (1+T0)/(1+phi)
    same(ratio*b/U, (a+t)*z/(h*(t+z)), "k0 integrand")

    # Differentiation at fixed t with L'=Q(1+k), R0'=-Q.
    L, Q, r0, k, kp, lp, rp = symbols("L Q R0 k kp lp rp", positive=True)
    same((C*(D-C)/t), T0, "right integral boundary argument")
    same(diff(C, a), -1, "orientation at the right endpoint")
    # Leibniz boundary term for (integral P(phi)*b)/Q.
    moment, moment_derivative = symbols("moment interior_derivative")
    quotient = moment/Q
    boundary = Q*b.subs({z: a, U: V})
    dq = (diff(quotient, moment)*(moment_derivative+boundary)
          +diff(quotient, Q)*Q*qd)
    same(dq.subs(moment, k*Q), V*a/h+moment_derivative/Q-k*qd,
         "derivative of k including boundary term")
    B = L/(1+k)**2-r0
    dB = diff(B, L)*Q*(1+k)+diff(B, r0)*(-Q)+diff(B, k)*kp
    same(dB/Q, 1+1/(1+k)-2*L*kp/(Q*(1+k)**3), "derivative of B")
    # lp=sqrt(L), rp=sqrt(H+R0). The factor that fixes the sign is positive.
    H = symbols("H", nonnegative=True)
    deriv = Q*(1+k)/(2*lp)-Q/(2*rp)
    same(diff(lp+rp, lp)*Q*(1+k)/(2*lp)-diff(lp+rp, rp)*Q/(2*rp),
         deriv, "derivative of the maximand")
    same(deriv*2*lp*rp*((1+k)*rp+lp)/Q,
         ((1+k)**2*(H-B)).subs({L: lp**2, r0: rp**2-H}), "sign of maximand")
    at_end = integrate(z/(t*(t+z)), (z, 0, 1-t))
    same(1+at_end, 1/t+log(t), "1+k at the right endpoint")
    same(diff(1/t+log(t), t), -(1-t)/t**2, "1+k >= 1 at that endpoint")


def exclude_large_argument():
    # C is now treated as an independent variable, t=h-C.
    c, v = symbols("C v", positive=True)
    d = a+c
    den = c-z*(d-z)
    y = z*(d-z)/(h-c)
    u = h*z*(d-z)/den
    same(phi.subs({t: h-c, z: u}, simultaneous=True), y, "matching arguments")
    same(den-c*h, (a-z)*(c-z), "positive denominator for z<=min(a,C)")
    same(diff(y, z), ((a-z)+(c-z))/(h-c), "monotone right argument")
    same(diff(u, z), h*c*(d-2*z)/den**2, "monotone substitution")
    same(u.subs(z, 0), 0, "matched lower endpoint")
    same(u.subs(z, c), a, "matched upper endpoint c")
    same(u.subs(z, a), a, "matched upper endpoint a")
    ratio = cancel(u/z)
    same(diff(ratio, z), h*((d-z)**2-c)/den**2, "extremum of length ratio")
    same(ratio.subs(z, 0), h*d/c, "first branch")
    same(ratio.subs(z, c), a/c, "last branch")
    same(ratio.subs({c: v**2, z: a+v**2-v}, simultaneous=True),
         h/(2*v-a-v**2), "middle branch")
    # Integration by parts, with K=P(y(z)), K'=-negative_derivative.
    kernel_value, negative_derivative = symbols("K negative_derivative", positive=True)
    for primitive in (u, z):
        product_derivative = (diff(primitive, z)*kernel_value
                              -primitive*negative_derivative)
        same(diff(primitive, z)*kernel_value-product_derivative,
             primitive*negative_derivative, "sign in integration by parts")
    # In the middle branch c=v², a<v and v<1.
    same(2*v-(a+v**2), (v-a)+v*(1-v), "positive middle denominator")
    same(diff(h*d/c, c), -a*h/c**2, "decrease of first branch")
    same(diff(a/c, c), -a/c**2, "decrease of last branch")
    same(diff(h/(2*v-a-v**2), v), -2*h*(1-v)/(2*v-a-v**2)**2,
         "decrease of middle branch")
    same((h*d/c-h/(2*v-d)).subs({c: v**2, a: v-v**2}, simultaneous=True),
         0, "joining first and middle branches")
    same((a/c-h/(2*v-d)).subs({c: v**2, a: v}, simultaneous=True),
         0, "joining last and middle branches")

    c0 = h/(1+a)
    d0 = a+c0
    t0 = h-c0
    same((T0-1).subs(t, h-c), (1+a)*(c-c0)/(h-c), "T>=1 cutoff")
    same(d0**2-c0, a**2*(3+a**2)/(1+a)**2, "no first branch at cutoff")
    border = a**3+a**2+a-1
    same(a**2-c0, border/(1+a), "middle or last branch")
    require(border.subs(a, R(1, 2)) < 0 < border.subs(a, R(11, 20)), "border")
    same(diff(border, a), 3*a**2+2*a+1, "border strictly increasing")

    # Cauchy with factors sqrt(z/(t+z)), sqrt(z*(t+z)).
    lower = (a+t)/h*integrate(z, (z, 0, a))**2/integrate(z*(t+z), (z, 0, a))
    same(lower, 3*a**2*(a+t)/(h*(4*a+6*t)), "Cauchy quotient")
    same(diff((a+t)*z/(h*(t+z)), t), -z*(a-z)/(h*(t+z)**2),
         "k0 decreases with t")
    ks = 3*a**2/(h*(5-a))
    same(lower.subs(t, t0), ks, "Cauchy lower bound at cutoff")
    # In the middle branch 2 sqrt(C)-D>0. Squaring compares positive sides.
    first = (4*c0*(1+ks)**4-(d0*(1+ks)**2+h)**2)*(1+a)**2*h**4*(5-a)**4
    last = ((1+ks)**2-a/c0)*h**2*(5-a)**2
    polynomial_box(first, [(a, 0, R(11, 20))], (12,), 2,
                   R(291315813960699, 32768000000000), "middle")
    polynomial_box(last, [(a, R(1, 2), 1)], (5,), 0, R(3, 16), "last")


def small_argument():
    T, v, y = symbols("T v y", positive=True)
    t_expr = a*h/(a+T)
    same(T0.subs(t, t_expr), T, "parameter T")
    same((C/(1-C)).subs(t, t_expr), h*T/(a*(1+T)), "C/(1-C)")
    same(t_expr/a, h/(a+T), "parameter y")
    same(((a+t)*z/(h*(t+z))).subs({z: a*v, t: a*y}, simultaneous=True)*a,
         a**2*(1+y)*v/(h*(v+y)), "k0 rescaled")

    # Orthogonality with respect to v dv; an exact positive remainder.
    q = v**2-R(6, 5)*v+R(3, 10)
    qn = q.subs(v, -y)
    for j in (1, 2):
        same(integrate(v**j*q, (v, 0, 1)), 0, "orthogonal polynomial")
    same((q-qn)/(v+y), v-y-R(6, 5), "linear quotient")
    rem = cancel(v*(q**2-qn**2)/(v+y))
    same(integrate(rem, (v, 0, 1)), -qn*(y/2+R(4, 15)), "square remainder")

    # Bound r^(10/9) by a chord; its second derivative is positive.
    same(diff(v**R(10, 9), v, 2), R(10, 81)*v**(-R(8, 9)), "convexity")
    require(2**10 < R(13, 6)**9, "chord bound")
    same((a-z)/(t+z), (a-(a+t)*z/(t+z))/t, "integral for L/Q")
    same((C/t).subs(t, t_expr), T/a, "secant multiplier")
    same((1+T0)/(1+phi), 1+C*(a-z)/(t+z), "secant argument")
    same(1+T0-(1+T0)/(1+phi), (1+T0)*phi/(1+phi), "secant upper endpoint")

    eta = h/(a+T)
    k2 = cancel((a**2/h*(1+y)*(y/2+R(4, 15))/qn).subs(y, eta))
    Ls = cancel(a+R(7, 6)*(T/a)*(a**2-h*k2))
    k0 = symbols("k0", positive=True)
    raw_bound = a+R(7, 6)*(C/t)*(a**2-h*k0)
    same(Ls-raw_bound.subs(t, t_expr), R(7, 6)*T*h*(k0-k2)/a,
         "direction of comparison for L/Q")
    bs = R(10, 9)*a/h
    Js = (2-a)/h+R(10, 9)*h*T/(a*(1+T))
    poly = (1+v)**2*(2+v)-2*Ls*(bs+v*Js)
    actual_ratio, actual_derivative = symbols("L_over_Q dk")
    diff_bound = ((1+v)**3*(1+1/(1+v)-2*actual_ratio*actual_derivative/(1+v)**3)
                  -poly)
    same(diff_bound, 2*(Ls-actual_ratio)*(bs+v*Js)
         +2*actual_ratio*(bs+v*Js-actual_derivative), "lower bound on B' numerator")
    same(diff(poly, v, 2), 8+6*v, "convexity for k>=k2")
    W = 10*h**2+12*h*(a+T)+3*(a+T)**2
    same(W, 10*(a+T)**2*qn.subs(y, eta), "positive denominator")
    N1 = poly.subs(v, k2)*243*h**3*W**3
    N2 = diff(poly, v).subs(v, k2)*81*(1+T)*h**2*W**2
    box_t = (T, 0, 1)
    polynomial_box(N1, [(a, 0, R(1, 2)), box_t], (10, 7), 0,
                   R(7241553, 512), "value on left half")
    polynomial_box(N1, [(a, R(1, 2), 1), box_t], (10, 7), 0,
                   R(4608), "value on right half")
    polynomial_box(N2, [(a, 0, 1), box_t], (7, 6), 0,
                   R(1728), "derivative")


if __name__ == "__main__":
    kernel()
    derivative_identities()
    exclude_large_argument()
    small_argument()
    print("All identities and coefficient comparisons passed.")
