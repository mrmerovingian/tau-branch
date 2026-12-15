"""Finite-start FLRW reconstruction for 0.30. Units 8 pi G = 1."""
import csv
from functools import lru_cache
from math import exp, fsum
from pathlib import Path

if __package__:
    from .loaded import gauss, moments, shape, I
else:
    from loaded import gauss, moments, shape, I

DATA = Path(__file__).resolve().parents[1]/'data'/'kinetic-core.csv'
START, DELTA, T, BOUNCE, DS = -4.06, .02, 1.20, 1.22, 1.24
D0 = .65**1.5
NODES = tuple(gauss(64))
PANELS = tuple(gauss(8))


def step(z):
    return moments(z)[0]


def dust(t):
    return D0-1.5*t


def hubble(t):
    """Expansion rate and its proper-time derivative."""
    if t <= 0:
        return -1/dust(t), -1.5/dust(t)**2
    if t < DELTA:
        z = t/DELTA
        s, ds = step(z), shape(z)[0]/(I*DELTA)
        return (-(1-s)/dust(t)-s,
                ds*(1/dust(t)-1)-1.5*(1-s)/dust(t)**2)
    if t <= T:
        return -1., 0.
    if t < BOUNCE:
        z = (t-T)/DELTA
        return step(z)-1, shape(z)[0]/(I*DELTA)
    if t < DS:
        z = (t-BOUNCE)/DELTA
        return 40*step(z), 40*shape(z)[0]/(I*DELTA)
    return 40., 0.


@lru_cache(maxsize=10000)
def scale(t):
    """Comoving scale normalized to one at the minimum."""
    if t < 0:
        return scale(0.)*(dust(t)/D0)**(2/3)
    if t < DELTA:
        d = DELTA-t
        return scale(DELTA)*exp(-d*fsum(w*hubble(t+d*z)[0] for z, w in NODES))
    if t <= T:
        return exp(DELTA/2+T-t)
    if t <= BOUNCE:
        z = (t-T)/DELTA
        return exp(DELTA*(.5-z+moments(z)[1]))
    if t < DS:
        return exp(40*DELTA*moments((t-BOUNCE)/DELTA)[1])
    return exp(40*(t-1.23))


def times():
    for lo, hi, dx in ((-40600, 0, 200), (0, 200, 2), (200, 12000, 100),
                       (12000, 12400, 2), (12400, 16000, 20)):
        for j in range(lo, hi, dx):
            yield j/10000
    yield 1.6


def rows():
    # a/Theta = a_i + 2 integral a dt (constant F_S=1).
    previous, area = START, scale(START)
    for t in times():
        h = t-previous
        area += 2*h*fsum(w*scale(previous+h*z) for z, w in PANELS)
        previous = t
        H, Hdot = hubble(t)
        a = scale(t)
        theta = a/area
        theta_dot = H*theta-2*theta**2
        g = 2*(H-theta)
        gdot = 2*(Hdot-theta_dot)
        N = 2*theta**2
        D = 4*N
        k0 = -2*Hdot-3*H**2
        k1 = -2*Hdot-3*H*g
        k2 = D-k1+gdot-6*H*g-1.5*g*g
        yield dict(t=t, H=H, a=a, Theta=theta, N=N, D=D, F_S=1, G_S=4,
                   c2=.25, g=g, k0=k0, k1=k1, k2=k2, Hdot=Hdot, gdot=gdot)


def run():
    results = list(rows())
    with DATA.open('w', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=results[0], lineterminator='\n')
        writer.writeheader()
        writer.writerows(results)
    print(len(results), 'FLRW samples')
    for row in results:
        if row['t'] in (START, 0, DELTA, T, BOUNCE, DS, 1.25, 1.6):
            print(' '.join(f'{k}={row[k]:.10g}' for k in ('t', 'H', 'a', 'Theta', 'N', 'D')))


if __name__ == '__main__':
    run()
