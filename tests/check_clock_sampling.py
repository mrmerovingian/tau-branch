"""Exact algebra for clock-sampling.md. No numerical assumptions on the PDE."""
from fractions import Fraction as Q
from itertools import product


def weights(z):
    return ((z*z-z-Q(1, 12))/2, Q(13, 12)-z*z, (z*z+z-Q(1, 12))/2)


def mean(j, degree):
    m = degree+1
    return ((j+Q(1, 2))**m-(j-Q(1, 2))**m)/m


def interpolation():
    d = Q(3, 2)
    # Each side is polynomial of degree <=3, so four distinct exact
    # evaluations suffice for reproduction and the cubic defect.
    for z in (Q(-1), Q(0), Q(1, 2), d):
        for degree in range(4):
            recovered = sum(w*mean(j, degree)
                            for j, w in zip((-1, 0, 1), weights(z)))
            expected = z**3-Q(5, 4)*z if degree == 3 else 0
            assert z**degree-recovered == expected
    # Maximise all eight signed sums, including the stationary points.
    values = []
    for signs in product((-1, 1), repeat=3):
        def polynomial(x):
            return sum(w*sign for w, sign in zip(weights(x), signs))
        b = (polynomial(Q(1))-polynomial(Q(-1)))/2
        a = polynomial(Q(1))-polynomial(Q(0))-b
        values.extend([polynomial(-d), polynomial(d)])
        if a and abs(b/(2*a)) <= d:
            values.append(polynomial(-b/(2*a)))
    assert max(values) == Q(10, 3)
    # Interpolation of the primitive at the four bin edges.
    def A(x):
        return (x+d)*(x*x-Q(1, 4))
    def D(x):
        return 3*x*x+3*x-Q(1, 4)
    assert A(d) == 6 and A(Q(1, 2)) == 0
    assert D(Q(0)) == -Q(1, 4) and D(Q(1, 2)) == 2
    assert Q(1, 2)+2*d < 6
    for z in (Q(0), Q(1, 2), Q(1), d):
        assert A(z)+(d-z)*D(z) == -2*z**3+3*z*z+Q(9, 2)*z-Q(3, 4)
    # Cubic with third derivative one attains the endpoint error bound.
    assert (d**3-Q(5, 4)*d)/6 == Q(1, 4)


def bumps():
    # Positive half of the unscaled spline. Match value and slope at 1/2.
    x = Q(1, 2)
    assert 1-2*x*x == 2*(1-x)**2 and -4*x == -4*(1-x)
    assert 2*((x-2*x**3/3)+2*(1-x)**3/3) == 1
    assert 2*x*x/2 == Q(1, 4)  # integral of min(s,1-s) on [0,1]
    d0, c, C = Q(1, 10), Q(4, 5), Q(6, 5)
    assert C*d0**3/8 == Q(15, 100000)
    assert 5*C/(2*c) == Q(15, 4)
    for R, N in product((Q(1, 10), Q(1, 10000)), (1, 3, 9, 99, 511)):
        unit = R*d0**2/4
        radius = d0/(N+1)
        centres = [-d0+(2*i+1)*radius for i in range(N+1)]
        assert centres[0]-radius == -d0 and centres[-1]+radius == d0
        assert all(b-a == 2*radius for a, b in zip(centres, centres[1:]))
        assert R*radius**2/4 == unit/(N+1)**2
        for h in (radius, d0/2, d0):
            eta = C*R*h**3/8
            x = 8*eta/(C*R*d0**3)
            # Limit radius squared, cubed to avoid floating point roots.
            assert (R*h**2/(4*unit))**3 == x*x
            for eps in (Q(1, 4), Q(1, 100), Q(1, 10000)):
                scale = R*h**2/(4*(1+eps)**2)
                assert scale*4*(1+eps)**2/h**2 == R
                assert scale*2*(1+eps)/h <= R
                assert 0 < scale*(1-2*eps**2) < R*h*h/4
                assert C*scale*h/(2*(1+eps)) <= eta
        # General two-profile bound after normalising by the class radius.
        eta, delta, B = Q(1, 12345), Q(1, N), 7*R
        x = 8*eta/(C*R*d0**3)
        spread = Q(20, 3)*eta+B*delta**3/2
        cubed = 9*R*spread**2/(8*c*c*unit**3)
        assert cubed == 8*(5*C*x/(2*c)+3*B/(2*c*R)*(delta/d0)**3)**2


if __name__ == "__main__":
    interpolation()
    bumps()
    print("Bin averages, endpoint constants, bump and noise scales OK")
