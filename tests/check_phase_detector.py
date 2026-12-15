"""Uniform three-ball detector on homogeneous H^1(R^4).

SymPy checks the Green function normalization, ball-distance law, both
integration orders and the short/long-window constants. The stationary
numbers are numerical cross-checks, not interval enclosures. Requires SymPy
and mpmath. Run python3 -B tests/check_phase_detector.py.
"""
import mpmath as mp
import sympy as sp


def exact():
    r, z, t, L = sp.symbols('r z t L', positive=True)
    green = 1/(4*sp.pi**2*r**2)
    assert sp.simplify(-2*sp.pi**2*r**3*green.diff(r)) == 1

    # Intersect two unit three-balls at distance r by summing their caps.
    lens = 2*sp.pi*sp.integrate(1-z**2, (z, r/2, 1))
    p = 3*r**2*(1-3*r/4+r**3/16)
    assert sp.expand(4*sp.pi*r**2*lens/(4*sp.pi/3)**2 - p) == 0
    assert sp.factor(p - 3*r**2*(2-r)**2*(4+r)/16) == 0
    assert sp.integrate(p, (r, 0, 2)) == 1
    assert sp.integrate(2*(L-t)/L**2, (t, 0, L)) == 1

    # Integrate over |t1-t2| first. Its kernel is at most 1/r^2 and
    # also at most pi/(L*r) by dropping the negative logarithm.
    F = (2*L*sp.atan(t/r)/r-sp.log(1+t**2/r**2))/L**2
    assert sp.cancel(F.diff(t) - 2*(L-t)/(L**2*(t**2+r**2))) == 0
    K = 2*sp.atan(L/r)/(L*r)-sp.log(1+L**2/r**2)/L**2
    assert sp.simplify(F.subs(t, L)-F.subs(t, 0)-K) == 0
    assert sp.limit(K, L, 0, dir='+') == 1/r**2
    assert sp.limit(L*K, L, sp.oo) == sp.pi/r
    assert sp.integrate(p/r**2, (r, 0, 2))/(4*sp.pi**2) == 9/(16*sp.pi**2)
    assert sp.integrate(p/r, (r, 0, 2))/(4*sp.pi) == 3/(10*sp.pi)

    # For the opposite order, check an explicit primitive by differentiation.
    logpart = sp.log(1+r**2/t**2)
    G = (3*(r-t*sp.atan(r/t))
         - sp.Rational(9, 8)*(r**2-t**2*logpart)
         + sp.Rational(3, 16)*(r**4/4-t**2*r**2/2+t**4*logpart/2))
    assert sp.cancel(G.diff(r) - p/(r**2+t**2)) == 0
    kernel = (sp.Rational(9, 4) - 3*t*sp.atan(2/t) - 3*t**2/8
              + (9*t**2/8+3*t**4/32)*sp.log(1+4/t**2))
    assert sp.expand(G.subs(r, 2)-G.subs(r, 0)-kernel) == 0
    assert sp.limit(kernel, t, 0, dir='+') == sp.Rational(9, 4)
    assert sp.limit(t**2*kernel, t, sp.oo) == 1


def radial_integral(L):
    def integrand(r):
        density = 3*(2-r)**2*(4+r)/16  # p(r)/r^2
        if not L:
            return density
        if not r:
            return mp.mpf(0)
        x = L/r
        return density*(2*mp.atan(x)/x - mp.log1p(x*x)/x**2)
    return mp.quad(integrand, [0, L, 2] if 0 < L < 2 else [0, 2])


def time_integral(L):
    def kernel(t):
        if not t:
            return mp.mpf(9)/4
        s = t*t
        return (mp.mpf(9)/4 - 3*t*mp.atan(2/t) - 3*s/8
                + (9*s/8+3*s*s/32)*mp.log1p(4/s))
    if not L:
        return kernel(0)
    # Decade panels for the tail. At t=10^6 the analytic expression
    # subtracts terms of order 10^12 to leave a result of order 10^(-12).
    panels = [0]
    while 10**(len(panels)-1) < L:
        panels.append(10**(len(panels)-1))
    panels.append(L)
    return mp.quad(lambda t: 2*(L-t)*kernel(t)/L**2, panels)


def main():
    exact()
    with mp.workdps(70):
        previous = mp.inf
        short = 9/(16*mp.pi**2)
        long = 3/(10*mp.pi)
        print('lambda      n = rho * norm                 |difference of squared norms|')
        for label in ('0', '0.01', '0.1', '1', '10', '100', '1e6'):
            L = mp.mpf(label)
            a = time_integral(L)/(4*mp.pi**2)
            b = radial_integral(L)/(4*mp.pi**2)
            assert abs(a-b) < mp.mpf('1e-35')*a, label
            assert 0 < a < previous
            if L:
                assert a < min(short, long/L)
            else:
                assert mp.almosteq(a, short)
            previous = a
            print(f'{label:<11} {mp.nstr(mp.sqrt(a), 22):<30} {mp.nstr(abs(a-b), 4)}')
        assert abs(L*a/long - 1) < mp.mpf('1e-5')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run without -O.')
    main()
