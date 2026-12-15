"""Check 0.29 by quadratures and integral equations, independent of relay.py."""
import csv
from collections import defaultdict
from math import exp, fsum, isclose, isfinite, log1p, pi, sqrt
from pathlib import Path

DATA = Path(__file__).resolve().parents[1]/'data'
ETA, DELTA, T, H = 1/4096, .02, 1.2, 40
READ, DETECTOR = 1.25, .02
D0 = .65**1.5
AMPS = (0., 1e-6, 1e-5, 3e-5, 1e-4)
N = 8192


def close(x, y, tol=1e-11):
    assert isclose(x, y, rel_tol=0., abs_tol=tol), (x, y, x-y)
    return abs(x-y)


def cumulative(f, step):
    """Running Simpson integrals, including odd endpoints by quadratic interpolation."""
    assert len(f) % 2
    out = [0.]
    for j in range(0, len(f)-1, 2):
        a, b, c = f[j:j+3]
        out.extend((out[-1]+step*(5*a+8*b-c)/12, out[-1]+step*(a+4*b+c)/3))
    return out


def quad(f, a, b, n=256):
    h = (b-a)/n
    return h/3*(f(a)+f(b)+fsum((2+2*(j % 2))*f(a+j*h) for j in range(1, n)))


def interpolate(f, df, z):
    """Hermite interpolation on [0,1]."""
    n = len(f)-1
    i = min(n-1, max(int(n*z), 0))
    u = n*z-i
    return (f[i]+u*u*(3-2*u)*(f[i+1]-f[i])
            +u*(1-u)*((1-u)*df[i]-u*df[i+1])/n)


def bump(z):
    u = 2*z-1
    if abs(u) >= 1:
        return 0., 0.
    w = 1/(1-u*u)
    f = exp(-u*u*w)
    return f, (-4*u*w*w*f)**2


F, ENERGY = zip(*(bump(j/N) for j in range(N+1)))
I = quad(lambda z: bump(z)[0], 0., 1., N)
DS = [v/I for v in F]
S = cumulative(DS, 1/N)
Q = cumulative(S, 1/N)
J = cumulative(ENERGY, 1/N)
C = 4*pi*J[-1]/ETA
FRAC = [v/J[-1] for v in J]


def step(z):
    return 0. if z <= 0 else 1. if z >= 1 else interpolate(S, DS, z)


def primitive(z):
    return 0. if z <= 0 else z-.5 if z >= 1 else interpolate(Q, S, z)


def P(x):
    return x-2*sqrt(x)+2*log1p(sqrt(x))


def late(t):
    # Integrate 1/a. Above the smooth turn-on the exponential is exact.
    def tail(s):
        return exp(-H*(s-T-1.5*DELTA))
    t1 = T+2*DELTA
    z = min(1., (t-T-DELTA)/DELTA)
    ramp = DELTA*quad(lambda u: exp(-H*DELTA*primitive(u)), z, 1.)
    return DETECTOR+ramp+(tail(max(t, t1))-tail(READ))/H


def changing(t):
    # Integrating factor for x' + (1-S)x = -1.
    def factor(z):
        return exp(DELTA*(z-primitive(z)))
    z = (t-T)/DELTA
    return (factor(1.)*X22+DELTA*quad(factor, z, 1.))/factor(z)


def arrival(x):
    return T06-quad(lambda u: 1/(1+u+(1/sqrt(u)-u)*step((u-.6)/.2)), .6, x)


X22 = late(T+DELTA)
XT = changing(T)
T06 = T+log1p(XT)-log1p(.6)
T08 = arrival(.8)
VC = T08+P(.8)-P(8)
V0 = VC-ETA/2


def check_inward(points, A):
    assert len(points) == (711 if A else 1571)
    assert all(t < u and x > y for (t, x), (u, y) in zip(points, points[1:]))
    close(points[0][0], VC)
    close(points[0][1], 8)
    close(points[-1][1], .90 if A else DETECTOR)
    if not A:
        close(points[-1][0], READ)
    errors = []
    for t, x in points:
        if x >= .8:
            errors.append(close(t+P(x)-P(8), VC))
            if t <= 0:
                assert x > (.8**1.5-1.5*t)**(2/3)+.1
        elif x >= .6:
            errors.append(close(t, arrival(x)))
        elif t < T:
            errors.append(close(x, (1+XT)*exp(T-t)-1))
        elif t <= T+DELTA:
            errors.append(close(x, changing(t)))
        else:
            errors.append(close(x, late(t)))
    return max(errors)


def horizon_layer(mass):
    # R=(x_H-1)/(2 mass), extended continuously to mass=0. Use Picard
    # iteration of the final-value integral equation rather than a stepper.
    def slopes(r):
        return [ETA/2*(u-f)/(1+2*mass*u) for u, f in zip(r, FRAC)]
    r = [1.]*(N+1)
    for _ in range(6):
        integral = cumulative(slopes(r)[::-1], 1/N)
        previous, r = r, [1-q for q in reversed(integral)]
    assert max(abs(a-b) for a, b in zip(previous, r)) < 1e-14
    assert all(f-2e-13 <= u <= 1+2e-13 for u, f in zip(r, FRAC))
    return r, slopes(r)


def surface_time(dx):
    return (.8**1.5-(1+dx)**1.5)/1.5


def vacuum_excess(d0, v, dx):
    # Exact Schwarzschild relation v-v0=2(dx-d0+log(dx/d0)).
    # Keep it regular even for the zero-mass increment.
    return d0*exp(.5*(v-V0)+d0-dx)


def surface(d0):
    dx = d0
    for _ in range(10):
        v = surface_time(dx)+P(1+dx)-P(8)
        old, dx = dx, vacuum_excess(d0, v, dx)
    close(dx, old, 1e-15)
    return surface_time(dx), 1+dx


def dust(ts, n):
    # In the inhomogeneous dust, t(y) = ts - integral_y^.8 x_y(s,t(s)) ds.
    # Solve the whole Volterra equation on a uniform comoving grid.
    shells = []
    for j in range(n+1):
        z = 1-j/n
        y = .5+.3*z
        d = .65+.3*primitive(z)
        shells.append((y, d**1.5, y*step(z)/d))
    times = [ts]*(n+1)
    for _ in range(18):
        slopes = []
        for (_, D, p), t in zip(shells, times):
            u = 1-1.5*t/D
            slopes.append(((1-p)*u+p)/u**(1/3))
        old = times
        times = [ts-v for v in cumulative(slopes, .3/n)]
    assert max(abs(t-u) for t, u in zip(old, times)) < 2e-14
    c = (D0-1.5*times[-1])**(1/3)+.5/1.3
    result = []
    for j in range(100):
        y = j/200
        b = c-y/1.3
        result.append(((D0-b**3)/1.5, y*b*b/.65))
    for j in range(n, -1, -n//360):
        y, D, _ = shells[j]
        t = times[j]
        result.append((t, y*(1-1.5*t/D)**(2/3)))
    return result


def check_horizon(points, row):
    m = C*row['A']**2
    assert len(points) == 782
    assert all(t < u and x <= y+2e-13 for (t, x), (u, y) in zip(points, points[1:]))
    r, dr = horizon_layer(m)
    xc = 1+2*m*r[N//2]
    tc = VC+P(8)-P(xc)
    d0 = 2*m*r[0]
    ts, xs = surface(d0)
    fine, coarse = dust(ts, 2880), dust(ts, 1440)
    assert len(fine) == len(coarse) == 461
    assert max(abs(t-u) for (t, _), (u, _) in zip(fine, coarse)) < 3e-12
    close(row['mass'], m, max(1e-22, m*1e-12))
    summary = dict(final=1+2*m, v0=V0, origin=fine[0][0], surface=ts, xsurface=xs,
                   cross=tc, xcross=xc, xT=XT, t06=T06, t08=T08)
    errors = [close(row[k], val) for k, val in summary.items()]
    assert V0 < row['origin'] < ts < 0 < tc < T08 < T06 < T < READ
    if m:
        assert 1 < xs < xc < 1+2*m and 1+m < xc
    for (t, x), (u, y) in zip(points, fine):
        errors.extend((close(t, u), close(x, y)))
    for t, x in points[len(fine):]:
        v = t+P(x)-P(8)
        z = (v-V0)/ETA
        if z < 0:
            expected = 1+vacuum_excess(d0, v, x-1)
        elif z <= 1:
            expected = 1+2*m*interpolate(r, dr, z)
        else:
            expected = 1+2*m
        errors.append(close(x, expected))
    pulse = points[-202:-1]
    for j, (t, x) in enumerate(pulse):
        errors.append(close(t+P(x)-P(8), V0+j*ETA/200))
    close(points[-1][0], READ)
    close(points[-1][1], 1+2*m)
    assert any(abs(t-tc)+abs(x-xc) < 1e-11 for t, x in points)
    return max(errors)


def main():
    close(S[-1], 1, 1e-13)
    close(Q[-1], .5, 1e-13)
    close(FRAC[N//2], .5, 1e-13)
    close(C, 4*pi/ETA*quad(lambda z: bump(z)[1], 0., 1., N//2), 1e-7)
    assert .02 < T08 and .58 < VC+P(8)-P(1) < .59
    assert X22 < .050 and XT < .071 and T06 < .799 and T08 < .712
    assert -4.07 < V0 < VC < -4.027
    # w >= -x/(D0-1.5t) gives an explicit comparison solution from x(V0)=0.
    lower = 1.3*((D0-1.5*V0)**(1/3)-sqrt(.65))
    assert lower > 1.38 > 1.02 > 1+2*C*max(AMPS)**2
    assert V0+P(8)-P(1.38) > 0  # even the front has not reached 1.38 by t=0
    # In the homogeneous core R' along the ingoing ray is h R - 1.
    # At the midpoint of the ramp h' = H/(DELTA I), so 8 pi T_kk=-2 h'<0
    # for the null vector normalized by dt(k)=1 on the reference geometry.
    r_mid = exp(H*DELTA*primitive(.5))*late(T+1.5*DELTA)
    r_read = exp(H*(READ-T-1.5*DELTA))*DETECTOR
    assert H*step(.5)*r_mid < 1 < 1.78 < H*r_read < 1.781
    assert -2*H/(DELTA*I) < -6600
    with (DATA/'relay.csv').open() as f:
        rows = [{k: float(v) for k, v in p.items()} for p in csv.DictReader(f)]
    assert tuple(p['A'] for p in rows) == AMPS
    tracks = defaultdict(list)
    with (DATA/'relay-track.csv').open() as f:
        for p in csv.DictReader(f):
            t, x = float(p['t']), float(p['x'])
            assert isfinite(t) and isfinite(x)
            tracks[float(p['A']), p['kind']].append((t, x))
    assert set(tracks) == {(a, k) for a in AMPS for k in ('in', 'horizon')}
    count = sum(map(len, tracks.values()))
    assert count == 8325
    inward = max(check_inward(tracks[p['A'], 'in'], p['A']) for p in rows)
    horizon = max(check_horizon(tracks[p['A'], 'horizon'], p) for p in rows)
    assert all(p['origin'] > q['origin'] and p['cross'] > q['cross']
               for p, q in zip(rows, rows[1:]))
    print(f'{len(rows)} cases, {count} samples, max residuals in={inward:.3g}, horizon={horizon:.3g}')
    print(f'v0={V0:.12f}, x_out(0)>={lower:.12f}, C={C:.9f}')


if __name__ == '__main__':
    main()
