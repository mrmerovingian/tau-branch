"""Independent tensor and boundary checks for notes/massive-end.md. SymPy 1.14."""
from functools import lru_cache
from itertools import combinations, product
import sympy as s


def zero(expr):
    residual = s.cancel(expr)
    assert residual == 0, s.factor(residual)


H, m, q, r, w = s.symbols('H m q r w', positive=True)
t, z, phi, y = s.symbols('t z phi y', real=True)
B = 1 - (q*m/(r-m))**2
f = (1-m/r)**2 - H**2*r**2
Q = m*s.sqrt(2*(1-q*q))
Y = q*m/(r-m)
psi = s.sqrt(6)*s.atanh(Y)
potential = 3*H**2*(1-y**4/q**2)/(1-y**2)**2
field_derivative = (1-y**2)/s.sqrt(6)  # dy/dpsi
dV = potential.diff(y)*field_derivative


def tensors():
    # Use z=cos(theta) so the chart is rational. Compute before substituting the solution.
    coords = (t, r, z, phi)
    indices = range(4)
    b, n = s.Function('b')(r), s.Function('n')(r)
    g = (-b*n, b/n, b*r*r/(1-z*z), b*r*r*(1-z*z))

    @lru_cache(None)
    def gamma(i, j, k):
        numerator = ((g[i].diff(coords[j]) if i == k else 0)
                     + (g[i].diff(coords[k]) if i == j else 0)
                     - (g[j].diff(coords[i]) if j == k else 0))
        return s.cancel(numerator/(2*g[i]))

    @lru_cache(None)
    def curvature(i, j, k, l):
        return s.cancel(gamma(i, l, j).diff(coords[k])-gamma(i, k, j).diff(coords[l])
                        + sum(gamma(i, k, a)*gamma(a, l, j)-gamma(i, l, a)*gamma(a, k, j)
                              for a in indices))

    ric = s.Matrix(4, 4, lambda i, j: s.cancel(sum(curvature(k, j, k, i) for k in indices)))
    for i, j in combinations(indices, 2):
        zero(ric[i, j])
        zero(ric[j, i])
    mixed = [s.cancel(ric[i, i]/g[i]) for i in indices]
    scalar = s.cancel(sum(mixed))
    # In this diagonal chart R_ij,kl vanishes unless the unordered pairs coincide.
    pairs = list(combinations(indices, 2))
    for (i, j), (k, l) in combinations(pairs, 2):
        zero(curvature(i, j, k, l))
    sectional = [s.cancel(curvature(i, j, i, j)/g[j] -
                          (mixed[i]+mixed[j])/2 + scalar/6) for i, j in pairs]
    c2 = s.factor(4*sum(v*v for v in sectional))

    def evaluate(expr):
        return expr.subs({b: B, n: f}).doit()

    # Maxwell tensor normalized by the action -F^2/4.
    electric = s.zeros(4)
    electric[0, 1], electric[1, 0] = Q/r**2, -Q/r**2
    volume = b*b*r*r
    for i in indices:
        zero(sum((volume*electric[j, i]/(g[i]*g[j])).diff(coords[j]) for j in indices))
    norm = sum(electric[i, j]**2/(g[i]*g[j]) for i, j in product(indices, repeat=2))
    for i, j in product(indices, repeat=2):
        stress = sum(electric[i, k]*electric[j, k]/g[k] for k in indices)
        if i == j:
            stress += g[i]*(potential.subs(y, Y) - norm/4)
        if i == j == 1:
            stress += psi.diff(r)**2
        zero(evaluate(ric[i, j]-stress))

    wave = (B*r*r*f*psi.diff(r)).diff(r)/(B**2*r*r)
    zero(wave-dV.subs(y, Y))
    zero(dV.diff(y).subs(y, 0)/s.sqrt(6)-2*H**2)
    zero(evaluate(c2)-48*m*m*(r-m)**2/(r**8*B**2))
    print("OK: Ricci, Maxwell, scalar wave and contracted Weyl tensor")


def boundary():
    def at_end(expr):
        return s.cancel(expr.subs(r, 1/w)).subs(w, 0)

    F = s.cancel(w**2*f.subs(r, 1/w))
    b = s.cancel(B.subs(r, 1/w))
    metric = b*s.Matrix([[-F, 1], [1, 0]])
    zero(metric.det().subs(w, 0)+1)
    zero(metric.inv()[1, 1].subs(w, 0)+H*H)
    limit_psi = s.cancel(psi.subs(r, 1/w).diff(w)).subs(w, 0)
    zero(limit_psi - s.sqrt(6)*q*m)
    slope = 1 + r*B.diff(r)/(2*B)  # r R'/R
    zero(at_end(-f*slope**2/(B*r**2))-H**2)
    c2 = 48*m*m*(r-m)**2/(r**8*B**2)
    limit_mass2 = at_end((r*r*B)**3*c2/48)
    zero(limit_mass2-m*m)
    zero(at_end((1-f*slope**2-H**2*r*r*B)/2)-3*H**2*q*q*m*m/2)
    zero(Q**2/2+limit_psi**2/6-limit_mass2)
    discriminant = H*(s.sqrt(6*limit_mass2)+limit_psi)**2-s.sqrt(6)*limit_psi
    zero(discriminant-6*m*(H*m*(1+q)**2-q))
    print("OK: conformal end, expansion, Weyl and Misner-Sharp limits")


def horizons():
    rs = (1+q)*m
    zero(B.subs(r, rs))
    zero(f.subs(r, rs)-(q/(1+q)-H*rs)*(q/(1+q)+H*rs))
    # H=1 fixes units. The same potential has both orderings of the two radii.
    a = s.Rational(1, 3)
    for M, black in [(s.Rational(1, 8), False), (s.Rational(2, 9), True)]:
        expected = M > a/(1+a)**2
        assert bool(expected) == black
        rb = (1-s.sqrt(1-4*M))/2
        rc = 1-rb
        assert bool((1+a)*M < rb) == black
        assert (1+a)*M < rc
        for root in [rb, rc]:
            zero(f.subs({r: root, m: M, H: 1}))

    rb, rc, lower = map(s.Rational, ['1/3', '2/3', '8/27'])
    values = {q: a, H: 1, m: s.Rational(2, 9)}
    zero(rb**2*B.subs(values).subs(r, rb)-s.Rational(5, 81))
    zero(rc**2*B.subs(values).subs(r, rc)-s.Rational(35, 81))
    # Nonnegative coefficients after r=(lower+rb*y)/(1+y) prove both inequalities
    # for the full interior, including the endpoint limits.
    for expr in (s.Rational(5, 9)-B, -f/(rb-r)-s.Rational(5, 9)):
        val = s.cancel(expr.subs(values).subs(r, (lower+rb*y)/(1+y)))
        for part in s.fraction(val):
            assert min(s.Poly(part, y).all_coeffs()) >= 0
    zero(2*s.sqrt(rb-lower)-2/s.sqrt(27))
    print("OK: horizon ordering, areal radii, infall time bound")


if __name__ == '__main__':
    tensors()
    boundary()
    horizons()
