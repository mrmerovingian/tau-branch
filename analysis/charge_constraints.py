"""Screen a charged cylinder with two smooth charged Klein–Gordon shells."""
from math import exp, fsum, sqrt

import bridge
from transit import save

D = .02
B0 = -.5
COUPLING = 1.e8
N = 2000
CHARGES = (0., .001, .005, .01)


def cylinder(radius, q, distance):
    """Radial expansion and neutral speed at |zeta| <= 4.1."""
    u = max(0., min(1., 10*(distance-4)))
    b = B0 + (D-B0)*bridge.step(u)
    return b, sqrt(2*(1+D*D+2*D*b-3*radius**2-q*q))


def bump(y):
    u = 10*y-1
    if abs(u) >= 1:
        return 0., 0.
    w = 1/(1-u*u)
    value = exp(1-w)
    return value, -20*u*w*w*value


def geometry(radius, n):
    """Neutral radial metric and cumulative integral of the squared bump."""
    assert n % 10 == 0
    points = []
    mu, _, _ = bridge.transition(radius, n, points)
    tail = [0.]*(n+1)
    dy = .5/n
    for i in range(2*n//5-1, -1, -1):
        panel = (bump(i*dy)[0]**2 + 4*bump((i+.5)*dy)[0]**2 + bump((i+1)*dy)[0]**2)
        tail[i] = tail[i+1] + dy*panel/6
    return mu, points, tail


def fields(p, integral, tail, radius, q, side, coupling):
    """All fluxes use one orientation, from left to right. Derivatives scale by R0."""
    u = min(1., coupling*radius/128)
    h = sqrt(q/(.01*u))
    beta = sqrt(2)*u/(coupling*radius*integral)
    x = p['x']
    b, db = bump(p['y'])
    psi = .01*h*b
    gradient = side*.01*h*db
    pi = -side*beta*h*b/(x*x)  # imaginary part
    electric = sqrt(2)*q*(tail/integral)/(x*x)
    density = coupling*radius*psi*pi
    extra = .5*(electric**2 + pi**2 + gradient**2) + radius**2*psi**2
    neutral = sqrt(p['pi_scale']**2-2*extra) if extra else p['pi_scale']
    return psi, gradient, pi, electric, density, extra, neutral


def diagnostics(eps, mass, radius, q, geo, coupling=COUPLING):
    assert 0 < radius <= .002 and coupling > 0
    assert 0 <= q <= .01*min(1., coupling*radius/128)
    mu, points, tail = geo
    n = len(points)-1
    dy = .5/n
    peak = hamiltonian = gauss = 0.
    reserve = float('inf')
    charges = []
    for side in (-1, 1):
        charge, flux = [], []
        for i, p in enumerate(points):
            x, g = p['x'], p['gamma']
            psi, grad, pi, electric, rho, extra, speed = fields(
                p, tail[0], tail[i], radius, q, side, coupling)
            # Integrate matter charge, with no use of the endpoint electric flux.
            charge.append(x*x*rho/sqrt(2))
            flux.append(x*x*electric)
            if i <= 2*n//5:
                reserve = min(reserve, .5*speed**2)
            peak = max(peak, extra)
            if 2 <= i <= n-2:
                # Check the geometric side of the constraint by differentiating Gamma.
                dg = (points[i-2]['gamma'] - 8*points[i-1]['gamma']
                      + 8*points[i+1]['gamma'] - points[i+2]['gamma'])/(12*dy)
                geom = (1-g*g-2*x*dg)/(x*x)+3*(D*D-radius**2)
                matter = .5*(speed**2 + electric**2 + pi**2 + grad**2) + radius**2*psi**2
                hamiltonian = max(hamiltonian, abs(geom-matter))
        charges.append(dy*(charge[0]+charge[-1]+fsum(
            (4 if i % 2 else 2)*charge[i] for i in range(1, n)))/3)
        for i in range(2, n-1):
            df = (flux[i-2]-8*flux[i-1]+8*flux[i+1]-flux[i+2])/(12*dy)
            gauss = max(gauss, abs(side*df - sqrt(2)*charge[i]))
    return dict(eps=eps, q=q, r0=radius, Q_center=radius*q, e_r0=coupling*radius,
                p_star=cylinder(radius, q, 0)[1], peak_added=peak, min_reserve=reserve,
                left_q=charges[0], right_q=charges[1], gauss=gauss,
                hamiltonian=hamiltonian, mass_match=abs(mu*radius/mass-1))


def rows(n=N):
    for row in bridge.rows():
        radius, _, _ = bridge.fit(row['mass'], 800)
        geo = geometry(radius, n)
        for q in CHARGES:
            yield diagnostics(row['eps'], row['mass'], radius, q, geo)


if __name__ == '__main__':
    save('charge-constraints.csv', list(rows()))
