"""Independent checks of the clock table, mass coefficients and null boundary."""
from fractions import Fraction
import json
from math import erf, sqrt, log
from pathlib import Path

import numpy as np
import sympy as sym

ROOT = Path(__file__).resolve().parents[1]


def clock():
    def table(name):
        return np.loadtxt(ROOT/'data'/('horizon-'+name+'.csv'), delimiter=',', skiprows=1)

    fields, samples = table('pair'), table('readout')
    assert fields.shape == (2049, 10) and samples.shape == (73, 7)
    assert np.isfinite(samples).all()
    np.testing.assert_array_equal(samples[:, 0], np.arange(73)/4)
    content = (ROOT/'assets/readout-samples.js').read_text()
    data = json.loads(content.split('=', 1)[1].strip().rstrip(';'))
    np.testing.assert_array_equal(data['rows'], fields)
    np.testing.assert_array_equal(data['samples'], samples)
    for k in range(2):
        t, y = fields[:, 6+k], fields[:, 4+k]
        assert (np.diff(t) > 0).all() and t[0] == 0 and t[-1] > 18
        readings = []
        for x in samples[:, 0]:
            i = min(len(y)-4, max(0, np.count_nonzero(t < x)-2))
            z = (t[i:i+4]-x)*100
            readings.append(np.linalg.solve(np.vander(z, 4, increasing=True), y[i:i+4])[0])
        budget = np.cumsum(np.square(readings)[::-1])[::-1]
        prob = [.5+.5*erf(sqrt(x)/(sqrt(2)*.05)) for x in budget]
        for j, expected in enumerate([readings, budget, prob]):
            np.testing.assert_allclose(samples[:, 1+k+2*j], expected, rtol=0, atol=2e-15)
        assert (np.diff(prob) <= 0).all()
    print('Two clocks, 146 cubic readings, suffix sums, Gaussian probabilities & JS: OK')


def optimal():
    # Exact algebra used in the upper estimate for arbitrary timelike sampling.
    # a and b stand for sqrt(s), sqrt(w). The Cauchy and logarithm inequalities
    # are proved in the text. The dyadic comparison below uses powers of 2.
    a,b = sym.symbols('a b', positive=True)
    assert sym.cancel(4/(a*b)-16/(a+b)**2-4*(a-b)**2/(a*b*(a+b)**2)) == 0
    assert sym.cancel(2*(a-b)/((a*a-b*b)/2)-4/(a+b)) == 0
    for k in range(55):
        for l in range(55):
            x,y = 1<<k,1<<l
            # Square the term containing the square root in (39)'s sum.
            assert Fraction(x**3*y,(x+y)**4) <= Fraction(1,1<<abs(k-l))
            assert Fraction(x*x,(x+y)**4) <= Fraction(1,1<<abs(k-l))
    # Recover the leading log in the static and optimized budgets by summing
    # the explicit windowed pulse weights, including starts inside the taper.
    for n in (32, 97, 1024, 16384):
        j = np.arange(1,2*n+1)
        tail = np.minimum(1, 2-j/n)**2/j
        actual = np.cumsum(tail[::-1])[::-1]
        expected = np.maximum(0,np.log(n/(1+j)))
        assert np.max(abs(actual-expected)) < 3
    # Independent Gaussian decision probabilities from the limiting formulas.
    import mpmath as mp
    with mp.workdps(45):
        for factor, answers in [(1,[99.43,96.32,50]), (1/mp.sqrt(3),[97.27,91.30,50])]:
            for theta, answer in zip([0,.5,1], answers):
                remaining_mass = mp.mpf('0.002')*(1-theta)
                p = mp.ncdf(mp.sqrt(8*remaining_mass*factor)/mp.mpf('0.05'))
                assert round(float(100*p),2) == answer
    print('Trajectory bounds, tapered sums and limits (33), (36)–(41): OK')


def coefficients():
    # Uniform cutoff estimates in (25) at N=32, the worst admissible N.
    q = Fraction
    energy = 24*q(1, 50)**2*(1+q(3, 8)+q(25, 8*31**2))
    low = q(49, 50)
    assert energy < q(133, 10000) and (2+low**-3)*energy < q(42, 1000)
    assert (1-2*energy) >= low**2 and (1-energy)/2 > low/2
    # Telescope the finite family. Only test the explicit horizon sequences,
    # not a numerical approximation to mass at infinity.
    for n in [32, 257, 4096, 65536]:
        i = np.arange(1, 2*n+1)
        f = np.minimum(1, 2-i/n)/np.sqrt(i)
        d = -np.diff(np.r_[0, f])
        assert abs(d.sum()) < 1e-14
        np.testing.assert_allclose(d[::-1].cumsum()[::-1], np.r_[0,f[:-1]], atol=2e-14)
        np.testing.assert_allclose(d.cumsum(), -f, atol=2e-14)
        assert np.max(d[1:]*i[:-1]**1.5) <= 2.5
        assert 0 <= f@f-log(n) <= 2
    # In the areal gauge, cancellation of the mass itself in (31), and the
    # first two coefficients for t=v^(-1/2). O(t^2 log^2 t) relative errors
    # in 2r/v, b and 2 lambda do not affect either coefficient.
    r, m, dm, lam = sym.symbols('r m dm lam', positive=True)
    F = 1-2*m/r
    deriv = -r**2*(2*m/(r**2*F)-(F.diff(r)+F.diff(m)*dm/lam)/F)
    assert sym.cancel(deriv+2*r*dm/(lam*F)) == 0
    t, e, K = sym.symbols('t e K')
    r0 = 1/(2*t**2)
    rDu = sym.expand(-e*t-(-2*e/t+K)/(2*r0))
    assert rDu == e*t-K*t**2
    leading = sym.expand(-4*r0*rDu**2/2)
    assert leading.coeff(t, 0) == -e**2 and leading.coeff(t, 1) == 2*e*K
    assert sym.expand(rDu**2/2).coeff(t, 2) == e**2/2
    alpha, step = sym.symbols('alpha step', positive=True)
    assert sym.cancel((4*e**2*alpha/step)/(e**2/2)) == 8*alpha/step
    print('Finite trains, contraction, coefficients (26), (27), (30), (31): OK')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run without -O.')
    clock()
    coefficients()
    optimal()
