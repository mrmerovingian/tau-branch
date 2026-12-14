"""Two capped CMC fragments joined through a Kottler minimum, 8 pi G = 1."""
import csv
from decimal import Decimal, localcontext
from math import cos, fsum, pi, sin, sqrt
from pathlib import Path

if __package__:
    from .sky_constraints import _north, bump
else:
    from sky_constraints import _north, bump


ANGLE, CUT = .15, 1.74
A, H = 1/cos(ANGLE), -sin(ANGLE)
Q = 1-H*H
AMPLITUDES = (.08, .04, .02, .01)
DEST = Path(__file__).resolve().parents[1] / 'data' / 'bridge-constraints.csv'


def roots(mass):
    """Small and large roots of U and F. Preserve the order-M^3 gap."""
    with localcontext() as ctx:
        ctx.prec = 50
        twice = 2*Decimal(str(mass))
        h2 = Decimal(str(H))**2
        def pair(q):
            s = twice
            for _ in range(12):
                s = twice+q*s**3
            return s, ((4/q-3*s*s).sqrt()-s)/2
        s, maximum = pair(1-h2)
        b, horizon = pair(Decimal(1))
        gap = h2*s**3/(1-b*b-b*s-s*s)
        return dict(r_star=s, r_b=b, r_cos=horizon, r_max=maximum, gap=gap)


def _cap(eps, n):
    """Interpolate within the vacuum and integrate dl=a psi² dchi."""
    scaled = eps*cos(.36)/cos(ANGLE)
    u, d, _, _ = _north(scaled, n, .6, lambda x: bump(x, 1.30, .08))
    # The original southern shell is discarded. Use the empty reflected interval.
    step = pi/n
    y = pi-CUT
    i = int(y/step)
    t = (y-i*step)/step
    v, w = u[i], u[i+1]
    b, c = step*d[i], step*d[i+1]
    k2 = 3*(w-v)-2*b-c
    k3 = 2*(v-w)+b+c
    at_cut = v+t*(b+t*(k2+t*k3))
    derivative = -(b+t*(2*k2+3*t*k3))/step
    radius = A*(1+at_cut)**2*sin(CUT)
    gamma = cos(CUT)+2*sin(CUT)*derivative/(1+at_cut)
    # Exact integral of the cubic Hermite interpolant to psi²-1 on each cell.
    def cell(v0, v1, d0, d1, dx):
        return dx*((v0*(2+v0)+v1*(2+v1))/2+dx*((1+v0)*d0-(1+v1)*d1)/6)
    cells = [cell(u[j], u[j+1], d[j], d[j+1], step) for j in range(n//2)]
    part = cell(v, at_cut, d[i], -derivative, y-i*step)
    distance = A*(CUT+fsum(cells)+fsum(cells[i:])-part)
    v = u[-1]
    mass = -.5*A*v*(1+v)**2*(4+v*(6+v*(4+v)))
    return mass, radius, gamma, distance


def length(star, span, segments=1024):
    """Proper length from the minimum to star+span. Integrate in sqrt(R-star)."""
    nodes = (.1834346424956498, .5255324099163290, .7966664774136267,
             .9602898564975363)
    weights = (.3626837833783620, .3137066458778873, .2223810344533745,
               .1012285362903763)
    step = sqrt(span)/segments
    def terms():
        for i in range(segments):
            for x, w in zip(nodes, weights):
                for sign in (-1, 1):
                    t = (i+.5*(1+sign*x))*step
                    r = star+t*t
                    yield w*sqrt(r/(1-Q*(r*r+r*star+star*star)))
    return step*fsum(terms())


def compute(eps, n=8192):
    if not 0 < eps <= .08 or n < 256 or n % 2:
        raise ValueError('Expected 0 < eps <= .08 and even n >= 256')
    m, radius, gamma, pole = _cap(eps, n)
    radii = {name: float(value) for name, value in roots(m).items()}
    star, gap = radii['r_star'], radii['gap']
    f = 1-2*m/radius-radius*radius
    bridge = length(star, radius-star)
    half = length(star, gap, 8)
    weyl = 48*m*m/star**6
    return dict(eps=eps, n=n, mass=m, r_cut=radius, gamma_cut=gamma, f_cut=f,
                **radii, gap_over_m3=gap/m**3, l_throat_cut=bridge,
                l_pole_cut=pole, l_total=2*(pole+bridge), l_trapped_half=half,
                f_star=-(H*star)**2, theta_star=2*H, weyl2_star=weyl,
                kretschmann_star=24+weyl,
                seam_residual=abs(gamma*gamma-f-(H*radius)**2))


def rows():
    for eps in AMPLITUDES:
        fine, coarse = compute(eps), compute(eps, 4096)
        fine['mass_diff'] = abs(fine['mass']-coarse['mass'])
        fine['length_diff'] = abs(fine['l_total']-coarse['l_total'])
        fine['quadrature_diff'] = abs(fine['l_throat_cut']-length(
            fine['r_star'], fine['r_cut']-fine['r_star'], 2048))
        # Extra digits preserve relative differences conditional on the computed M.
        fine.update({k: format(v, '.32g') for k, v in roots(fine['mass']).items()})
        with localcontext() as ctx:
            ctx.prec = 45
            s = Decimal(fine['r_star'])
            weyl = 48*Decimal(str(fine['mass']))**2/s**6
            fine['weyl2_star'] = format(weyl, '.32g')
            fine['kretschmann_star'] = format(weyl+24, '.32g')
        yield fine


if __name__ == '__main__':
    table = list(rows())
    with DEST.open('w', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=table[0].keys(), lineterminator='\n')
        writer.writeheader()
        writer.writerows(table)
    for r in table:
        print('eps={eps:g} M={mass:.10g} gap/M³={gap_over_m3:.12g} '
              'L={l_throat_cut:.12f} total={l_total:.12f}'.format(**r))
