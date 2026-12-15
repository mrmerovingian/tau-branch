"""Check the closed cap and the single asymptotically flat end in parent-cone.md.

Fractions certify the strict margins. Floating-point integrations are separate
checks of the formulas and estimates, not substitutes for a spacetime proof.
"""
from fractions import Fraction as F
from math import atan, atanh, cos, exp, fsum, log, pi, sin, sqrt, tan


def exact():
    # Machin formula, enclosing 4 atan(1/5)-atan(1/239) by alternating sums.
    def partial(n, m):
        return sum(F((-1)**k, (2*k+1)*m**(2*k+1)) for k in range(n))
    pi_lo = 16*partial(10, 5)-4*partial(3, 239)
    pi_hi = 16*partial(11, 5)-4*partial(4, 239)
    assert F("3.14159") < pi_lo < pi_hi < F("3.14160")
    # Integral of the smooth ramp is 1/2 by reflection.
    t1, t2, slope = F(".35"), F(".36"), F(".9")
    z1 = -2*t1
    z2 = z1 + (t2-t1)*(slope-2)/2
    c = slope*t2-z2
    assert z2 == F("-.7055") and c == F("1.0295")
    assert -pi_lo/2 < z1-2*(t2-t1) <= z2 <= z1+slope*(t2-t1) < 0
    assert F(1)/slope == F(10, 9)
    assert 2/slope-2 == F(2, 9)
    assert 0 < 1-slope and 2+slope > 0
    assert F("2.88") < (pi_lo/2+c)/slope < (pi_hi/2+c)/slope < F("2.90")

    def cos_sign(z):
        if abs(z) < pi_lo/2:
            return +1
        assert pi_hi/2 < abs(z) < 3*pi_lo/2
        return -1

    # Incoming and outgoing R derivatives, plus outward derivative on a slice.
    start, read = F("1.30"), F("2.12")
    t_p, x_p = t1, start-t1
    x_q = read-start
    outer = read+x_q
    t_b = (outer-x_p+t_p)/2
    x_b = outer-t_b
    assert outer == F("2.94") < 3 and read < pi_lo
    assert x_p+t_b-t_p == x_b == F("1.77") and t_b == F("1.17")
    assert start+pi_hi/4 < 3 and t2 < c/slope < start
    for t, x, signature in (
        (F(0), start, (-1, 1, 1)),
        (t_p, x_p, (-1, -1, 1)),
        (read, x_q, (1, 1, 1)),
        (t_b, x_b, (1, -1, -1)),
        (F(0), outer, (1, -1, -1)),
    ):
        z = -2*t if t <= t1 else slope*t-c
        assert abs(z) < pi_lo/2
        assert (-cos_sign(x+z), cos_sign(x-z), cos_sign(x)) == signature
        assert x+t <= outer

    # Initial R, Gamma at distance 3 and bootstrap on the taper.
    lo, hi = pi_lo-3, pi_hi-3
    assert lo-hi**3/6 > F(".14") and hi < F(".142")
    assert F(".989") < 1-hi**2/2 and 1-lo**2/2+hi**4/24 < F(".991")
    eps = F(".001")
    bound = (1-F(".98")**2+3*F(".15")**2)/(2*F(".13"))
    assert bound < F(".42")
    assert F(".14")-eps > F(".13") and F(".142")+eps < F(".15")
    assert F(".991")+eps*bound < 1 and F(".989")-eps*bound > F(".98")
    m_lo = F(".14")**3/2-F(3, 2)*F(".15")**2*eps
    m_hi = F(".142")**3/2
    assert F(".00133") < m_lo < m_hi < F(".00144")
    assert 2*m_hi < F(".13")
    print("Exact margins passed: launch, trapped sphere, centre, exit, outer corner and neck.")


def zeta(x):
    if x <= 0 or x >= 1:
        return float(x >= 1)
    v = 1/x-1/(1-x)
    w = exp(-abs(v))
    return w/(1+w) if v > 0 else 1/(1+w)


def rk4(rhs, t, state, h):
    def moved(rate, dt):
        return tuple(y+dt*k for y, k in zip(state, rate))
    k1 = rhs(t, state)
    k2 = rhs(t+h/2, moved(k1, h/2))
    k3 = rhs(t+h/2, moved(k2, h/2))
    k4 = rhs(t+h, moved(k3, h))
    return tuple(y+h*fsum((k, 2*l, 2*m, n))/6
                 for y, k, l, m, n in zip(state, k1, k2, k3, k4))


def taper(n):
    # Use a dimensionless width coordinate. Evolve m separately via density.
    def rhs(z, data):
        radius, gamma, mass = data
        rho = 3*(1-zeta(z))**2
        return (.001*gamma,
                .001*((1-gamma*gamma)/radius-rho*radius)/2,
                .001*rho*radius**2*gamma/2)
    y = sin(3), cos(3), sin(3)**3/2
    for j in range(n):
        y = rk4(rhs, j/n, y, 1/n)
        r, slope, mass = y
        assert .13 < r < .15 and -1 < slope < -.98 and .00133 < mass < .00144
        assert abs(2*mass-r*(1-slope*slope)) < 5e-15
    return y


def background(n):
    # Integrate h=a'/a, not Z=atan(h), and energy conservation independently.
    def rhs(t, y):
        h, a, phi, rho = y
        u = -2+2.9*zeta((t-.35)*100)
        phi_p = sqrt(2*(1-u)*(1+h*h))
        return (u*(1+h*h), h*a, phi_p, -3*h*(phi_p/a)**2)
    y = 0., 1., 0., 3.
    a2 = phi2 = None
    samples = {}
    for j in range(1, 212*n//100+1):
        y = rk4(rhs, (j-1)/n, y, 1/n)
        t = j/n
        h, a, phi, rho = y
        u = -2+2.9*zeta((t-.35)*100)
        potential = (2+u)*(1+h*h)/a**2
        assert potential > -1e-14 and 1-u > 0
        assert abs(rho-3*(1+h*h)/a**2) < 2e-9
        if t <= .35:
            assert abs(a*a-cos(2*t)) < 2e-12
            assert abs(phi-sqrt(1.5)*atanh(sin(2*t))) < 2e-12
        if t == .36:
            a2, phi2, v2 = a, phi, potential
        if t >= .36:
            z, z2 = .9*t-1.0295, -.7055
            assert abs(atan(h)-z) < 3e-11
            assert abs(a-a2*(cos(z2)/cos(z))**(10/9)) < 3e-11
            assert abs(phi-phi2-sqrt(.2)/.9*(atanh(sin(z))-atanh(sin(z2)))) < 3e-11
            assert abs(potential-v2*(cos(z)/cos(z2))**(2/9)) < 2e-10
        if t in (.35, .36, 1.17, 1.3, 2.12):
            x = abs(1.3-t) if t != 1.17 else 1.77
            samples[t] = (a, phi, potential, a*sin(x),
                          h*sin(x)-cos(x), h*sin(x)+cos(x))
    return samples


def main():
    exact()
    old, new = taper(200), taper(400)
    assert max(abs(x-y) for x, y in zip(old, new)) < 3e-13
    radius, gamma, mass = new
    print(f"Taper edge R={radius:.11f} Gamma={gamma:.11f} M={mass:.11f} 2M={2*mass:.11f}")
    coarse, fine = background(10000), background(20000)
    print("eta         a         phi             V            R      k-R      k+R")
    for eta, row in fine.items():
        assert max(abs(x-y) for x, y in zip(coarse[eta], row)) < 3e-10
        # At the regular centre the two values shown are one-sided limits.
        print(f"{eta:.2f}", *(f"{x:12.8f}" for x in row))


if __name__ == "__main__":
    main()
