"""Reflection-symmetric CMC data on the unit three-sphere, 8 pi G = 1."""
import csv
from math import cos, exp, fsum, pi, sin
from pathlib import Path


A = 1 / cos(.36)
AMPLITUDES = (.005, .01, .02, .04, .08)
GRIDS = (256, 512, 1024, 2048, 4096, 8192)
DEST = Path(__file__).resolve().parents[1] / 'data' / 'sky-constraints.csv'


def bump(chi, center=1.1, width=.08):
    x = (chi-center)/width
    return exp(1-1/(1-x*x)) if abs(x) < 1 else 0.


def _primitive(samples, step):
    """Integral at each node. Integrand even at left, odd at right."""
    # Integrate the degree-seven interpolant through i-3,...,i+4 on [i,i+1].
    g = samples[3:0:-1] + samples + [-v for v in samples[-2:-5:-1]]
    scale = step/120960
    total = 0.
    values = [total]
    for i in range(len(samples)-1):
        total += scale*(68323*(g[i+3]+g[i+4]) - 9531*(g[i+2]+g[i+5])
                        + 1879*(g[i+1]+g[i+6]) - 191*(g[i]+g[i+7]))
        values.append(total)
    return values


def _north(eps, n, background, signal=bump):
    """Return psi - 1, its chi derivative and Pi^2 through the equator."""
    if not (abs(eps) <= .08 and abs(background) <= 1):
        raise ValueError('Expected |eps| <= .08, |background| <= 1')
    if n < 8 or n % 2:
        raise ValueError('Internal grid size must be even and >= 8')
    step = pi/n
    x = [i*step for i in range(n//2+1)]
    p2 = [eps**2*(signal(t)**2+(background*bump(t, .91, .07))**2) for t in x]
    s = [sin(t) for t in x]
    c = [cos(t) for t in x]
    c[-1] = 0.
    left = [2*a*a*b for a, b in zip(s, c)]
    right = [a*(1-2*a*a) for a in s]
    factor = [0.] + [.5/a-a for a in s[1:]]
    u = [0.]*len(x)
    for iterations in range(1, 21):
        # Do not subtract two nearly equal fifth powers.
        g = [.75*v*v*(10+v*(10+v*(5+v))) + A*A/8*p*(1+v)**5
             for v, p in zip(u, p2)]
        integral = _primitive([a*y for a, y in zip(left, g)], step)
        remainder = _primitive([a*y for a, y in zip(right, g)][::-1], step)[::-1]
        update = [b*j+f*i for b, j, f, i in zip(c, remainder, factor, integral)]
        change = max(abs(v-w) for v, w in zip(u, update))
        u = update
        if change <= 1.e-15*max(map(abs, u)):
            break
    else:
        raise ArithmeticError('Conformal iteration failed')
    # The two integrands cancel in the derivative of the Green formula.
    du = [0.] + [-a*j - b*(.5/(a*a)+1)*i
                 for a, b, i, j in zip(s[1:], c[1:], integral[1:], remainder[1:])]
    return u, du, p2, iterations


def conformal(eps, n, background=0.0, signal=bump):
    """Return [psi(i*pi/n) for i in range(n+1)], including the two poles.

    Pi is the physical normal derivative. The early pair has relative
    amplitude background. No bit argument is needed since Pi^2 is unchanged.
    A custom signal must be smooth, bounded by one, supported in [1.02, 1.18]
    (or [1.22, 1.38] in case B), and mirrored in squared magnitude in the south.
    For case B pass eps*cos(.36)/cos(.15) in place of eps.
    """
    if not isinstance(n, int) or n <= 0:
        raise ValueError('Expected a positive integer n')
    stride = (128+n-1)//n
    if n*stride % 2:
        stride += 1
    u = _north(eps, n*stride, background, signal)[0]
    return [1+u[min(i, n-i)*stride] for i in range(n+1)]


def _marginal(u, du, mass, n):
    """Locate the large Kottler root and invert the areal radius on the slice."""
    a, b = .999, 1.
    for _ in range(50):
        r = (a+b)/2
        if r*(1-r*r) > 2*mass:
            a = r
        else:
            b = r
    radius = (a+b)/2
    a, b = 1.18, pi/2
    step = pi/n
    for _ in range(55):
        t = (a+b)/2
        i = int(t/step)
        z = t/step-i
        # Cubic Hermite interpolation of u on the northern hemisphere.
        v = ((1-z)**2*((1+2*z)*u[i]+z*step*du[i])
             + z*z*((3-2*z)*u[i+1]+(z-1)*step*du[i+1]))
        if A*(1+v)**2*sin(t) < radius:
            a = t
        else:
            b = t
    return radius, (a+b)/2


def _diagnostics(eps, n, coarse, fine):
    u, du, p2, iterations = coarse
    step = pi/n
    # Compare the invariant at the equator with the integral through the pulse.
    v = u[-1]
    mass = -.5*A*(1+v)**2*v*(4+v*(6+v*(4+v)))
    terms = []
    for i, (v, w, energy) in enumerate(zip(u, du, p2)):
        if energy:
            x = i*step
            length = A*(1+v)**2
            radius = length*sin(x)
            gamma = cos(x)+2*sin(x)*w/(1+v)
            terms.append(.25*energy*radius**2*gamma*length)
    radius, chi = _marginal(u, du, mass, n)
    return dict(eps=eps, n=n, iterations=iterations, psi_pole=1+u[0],
                psi_equator=1+u[-1], max_abs_psi_minus_1=max(map(abs, u)),
                max_abs_dpsi=max(map(abs, du)), mass_equator=mass,
                mass_shell=step*fsum(terms), r_marginal=radius, chi_marginal=chi,
                psi_diff_2n=max(abs(v-w) for v, w in zip(u, fine[0][::2])),
                dpsi_diff_2n=max(abs(v-w) for v, w in zip(du, fine[1][::2])))


def rows():
    for eps in AMPLITUDES:
        coarse = _north(eps, GRIDS[0], 0.)
        for n in GRIDS:
            fine = _north(eps, 2*n, 0.)
            yield _diagnostics(eps, n, coarse, fine)
            coarse = fine


if __name__ == '__main__':
    records = list(rows())
    with DEST.open('w', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=records[0].keys(), lineterminator='\n')
        writer.writeheader()
        writer.writerows(records)
    for row in records:
        if row['n'] == GRIDS[-1]:
            print('eps={eps:g}  max|psi-1|={max_abs_psi_minus_1:.9g}  '
                  'M={mass_equator:.9g}  chi_H={chi_marginal:.10f}  '
                  'diff={psi_diff_2n:.2g}'.format(**row))
