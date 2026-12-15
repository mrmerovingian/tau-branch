"""Location of the last unaffected sphere for the equal-offset detector.
Dimensionless equations on its expanding homogeneous side. See notes/clock-work.md.
"""
import csv
from math import asin, sin, sqrt
from pathlib import Path
from focusing import solve, step

H = 1/512
S0 = 18/16
VALUES = (0, 50, 100, 130, 150, 160, 180, 190, 200, 220, 240, 260, 280)
HEADER = 'pico s theta c Z Y q p I front gap energy'.split()
ROOT = Path(__file__).resolve().parents[1]


def rk(f, t, z, d):
    def shift(k, a):
        return tuple(x+a*d*y for x, y in zip(z, k))
    g = f(t, z)
    j = f(t+d/2, shift(g, .5))
    k = f(t+d/2, shift(j, .5))
    l = f(t+d, shift(k, 1))
    return tuple(x+d*(a+2*b+2*c+e)/6 for x, a, b, c, e in zip(z, g, j, k, l))


def background():
    eta, r, h = solve(16000)[-1][:3]
    return eta+H, sqrt(h*h+r*r-r**6/300)


def trace(pico, T, mu, m=400):
    norm = sqrt(.02)*(mu*H)**3
    B = 3*mu*(pico*1e-12)/norm
    xi0 = .98-T

    def hc(c):
        return sqrt(1-H**2*c*c+mu**4*H**6*c**6/300)

    def rhs(l, z):
        theta, c, Z, Y, q, p, I = z
        W, dW = step(l)
        bar = sqrt(1-H**2*Z**2+(norm/mu)**2*(Y/2+B**2*(p*p+W*q*q))/3)
        dt = c*c/(16*sqrt(Y))
        return (dt, -hc(c)/16, -bar*Z*dt, -6*bar*Y*dt-2*B**2*q*q*dW,
                -p*dt, (W*q-3*bar*p)*dt, Z*dt)

    z = (0.,)
    for i in range(40):
        z = rk(lambda _, a: (hc(a[0]),), i*S0/40, z, S0/40)
    c0, = z
    z = (0., c0, c0, c0**6, 1., 0., 0.)
    assert m % 40 == 0
    for i in range(5*m//2+1):
        if i % (m//40) == 0:
            theta, c, Z, Y, q, p, I = z
            front = (asin(c/Z*sin(xi0+H*(1/8-I)))-xi0)/H
            energy = (Y/2+B**2*(p*p+step(i/m)[0]*q*q))/Z**6
            yield (pico, S0-i/(16*m), *z, front, front-30/32, energy)
        if i < 5*m//2:
            z = rk(rhs, i/m, z, 1/m)


if __name__ == '__main__':
    T, mu = background()
    print('T', T, 'mu', mu)
    with (ROOT/'data/readout-front.csv').open('w', newline='') as fp:
        writer = csv.writer(fp, lineterminator='\n')
        writer.writerow(HEADER)
        for pico in VALUES:
            series = list(trace(pico, T, mu))
            writer.writerows(series)
            print(pico, *(round(x[-3], 5) for x in series[60::20]))
