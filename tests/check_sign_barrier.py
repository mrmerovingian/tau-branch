"""Exact algebraic checks for the multiplet barrier and its Kottler limit."""
from fractions import Fraction as Q
from itertools import product


def dot(x, y):
    # Positive target metric P^T P with P(x)=(x0+x1,x1).
    return (x[0]+x[1])*(y[0]+y[1])+x[1]*y[1]


def scale(c, x):
    return (c*x[0], c*x[1])


def models():
    lam = Q(3, 7)
    # Quadratic V in the orthonormal frame with eigenvalues 2/7 and 1/7.
    for a, b in product((Q(0), Q(-2), Q(1, 2)), (Q(0), Q(1, 4))):
        v = (2*(a+b)**2 + b*b)/14
        grad = ((2*a+b)/7, b/7)
        assert dot(grad, (a, b)) == 2*v
        assert dot(grad, grad) <= 4*v/7
        yield lam+v, v/3, scale(Q(1, 3), grad), Q(11, 21)
    # Exponential potentials sampled by their positive value.  Equality
    # holds in the algebraic majorant even for non-coordinate directions.
    for slope in ((Q(1), Q(0)), (Q(1), Q(1)), (Q(-2), Q(1))):
        rho = dot(slope, slope)
        assert rho < 6
        for v in (Q(1, 13), Q(3)):
            w = 2*v/(6-rho)
            grad = scale(w, slope)
            assert dot(grad, grad) == 2*w*(3*w-v)
            yield lam+v, w, grad, lam


def check_null():
    checked = nonnegative = 0
    for (U, W, grad, C), r, B, left, right in product(
            tuple(models()), (Q(1, 2), Q(1), Q(3, 2)),
            (Q(1, 3), Q(4)),
            ((Q(-1), Q(-2), (Q(1), Q(0))),
             (Q(-3), Q(1, 2), (Q(-2), Q(3)))),
            ((Q(-1, 4), Q(1), (Q(0), Q(0))),
             (Q(-2), Q(-1), (Q(1, 5), Q(-2))))):
        assert C+3*W >= U and dot(grad, grad) <= 2*W*(C+3*W-U)
        for (a, p, Y), (b, _, _) in ((left, right), (right, left)):
            # B=e^(-2p_metric), a=r_u, b=r_v, p=p_metric,u, Y=Phi_u.
            X = 4*r*B*a*b
            ruu = 2*p*a-r*dot(Y, Y)/2
            ruv = (r*r*U-1)/(4*r*B)-a*b/r
            Xu = 4*B*(a*a*b-2*p*r*a*b+r*ruu*b+r*a*ruv)
            Zu = Xu-3*r*r*a*W-r**3*dot(grad, Y)
            P = scale(1/a, Y)
            assert Xu/a == r*r*U-1-r*X*dot(P, P)/2
            shifted = tuple(i + r*r*j/X for i, j in zip(P, grad))
            rhs = (r*r*(U-3*W)-1 - r*X*dot(shifted, shifted)/2
                   + r**5*dot(grad, grad)/(2*X))
            assert Zu/a == rhs
            if X >= r**3*W:
                assert Zu >= (C*r*r-1)*a  # future, a negative!
                nonnegative += 1
            checked += 1
    assert 0 < nonnegative < checked
    print(f"{checked} null substitutions, {nonnegative} in the barrier region")


def check_threshold():
    C = Q(11, 21)
    assert 1-C*Q(4, 3)**2 == Q(13, 189)
    start = Q(3, 2)
    assert C*start**2 > 1
    # Compare to the minimum without rounding sqrt(1/C).
    intercept = start-C*start**3/3
    assert intercept == Q(51, 56)
    assert (intercept+Q(1, 64)-Q(1, 200))**2 > 4/(9*C)
    assert (intercept+Q(1, 128))**2 < 4/(9*C)
    # W=0, U=C. The exact mass function is X=-r f. At critical
    # mass it has a double root, above it the time integrand is exact.
    for rho, excess in product((Q(1, 2), Q(1), Q(7, 3)),
                               (Q(0), Q(1, 100), Q(2))):
        C, M, start = 1/rho**2, rho/3+excess, 2*rho
        X0 = 2*M-start+C*start**3/3
        for i in range(1, 41):
            r = rho*i/20
            f = 1-2*M/r-C*r*r/3
            F = X0+start-r-C*(start**3-r**3)/3
            assert F == -r*f == (r-rho)**2*(r+2*rho)/(3*rho**2)+2*excess
            if F:
                assert r/F == 1/(-f)
            else:
                assert r == rho and excess == 0 and C*r*r-1 == 0
    print("Threshold margins and degenerate Kottler limit OK")


if __name__ == "__main__":
    check_null()
    check_threshold()
