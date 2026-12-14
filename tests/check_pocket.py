"""Independent radial characteristics, redshift and focusing tests for pocket.csv."""
from csv import DictReader
from math import atanh, cosh, exp, inf, log, sinh, sqrt, tanh
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
DT = 0.02
D0 = 0.65**1.5
SHELL = 0.8**1.5
RED = sqrt(0.75)
RECEIVER = 0.006
TIMES = (0.04, 0.05, 0.06, inf)


def smooth(z):
    return z**3 * (10 - 15*z + 6*z*z)


def integral(z):
    return z**4 * (2.5 - 3*z + z*z)


def advance(f, t, x, h):
    k1 = h*f(t, x)
    k2 = h*f(t+h/2, x+k1/2)
    k3 = h*f(t+h/2, x+k2/2)
    k4 = h*f(t+h, x+k3)
    return x+(k1+2*k2+2*k3+k4)/6


def integrate(f, t0, t1, x=0.0, n=128):
    h = (t1-t0)/n
    for i in range(n):
        x = advance(f, t0+i*h, x, h)
    return x


def zero(f, lo, hi):
    assert f(lo) <= 0 <= f(hi)
    for _ in range(50):
        mid = (lo+hi)/2
        if f(mid) < 0:
            lo = mid
        else:
            hi = mid
    return (lo+hi)/2


def core_start(xd, n=128):
    return integrate(lambda t,x: -1-x*(1-smooth(t/DT))/(D0-1.5*t), DT, 0, xd, n)


def core(H, tr):
    # Integrate dx/dt in the actual x coordinate. Beyond 2*DT, the tail is exact.
    top = min(tr, 2*DT)
    x = RECEIVER
    if tr > top:
        x += (exp(-H*DT/2)-exp(-H*(tr-1.5*DT)))/H
    xd = integrate(lambda t,x: -exp(-H*DT*integral(t/DT-1)), top, DT, x)
    x0 = core_start(xd)
    assert 0 < x <= xd < x0 < 0.1
    return x0


def dust_slope(x, u):
    # Independent variable x, unknown u = -t. Recover the LTB label by inversion.
    w = 1.5*u
    if x <= 0.5*(1+w/D0)**(2/3):
        return 1/(1+x/(D0+w))
    if x**1.5 >= SHELL+w:
        return 1/(1+1/sqrt(x))
    lo, hi = 0., 1.
    for _ in range(46):
        z = (lo+hi)/2
        D = (0.65+0.3*integral(z))**1.5
        if (0.5+0.3*z)*(1+w/D)**(2/3) < x:
            lo = z
        else:
            hi = z
    return 1/(1+x/(D+w))


def route(H, tr, n=1280):
    x0 = core(H, tr)
    u = 0.0
    h = (4-x0)/n
    xs = us = None
    for i in range(n):
        x = x0+i*h
        v = advance(dust_slope, x, u, h)
        if xs is None and (x+h)**1.5 >= SHELL+1.5*v:
            step = zero(lambda s: (x+s)**1.5-SHELL-1.5*advance(dust_slope,x,u,s), 0, h)
            xs, us = x+step, advance(dust_slope, x, u, step)
        u = v
    assert xs is not None and 1 < xs < 4
    # Separate analytic check of the numerical vacuum leg.
    delay = 4-xs-2*(2-sqrt(xs))+2*log(3/(1+sqrt(xs)))
    assert abs(u-us-delay) < 2e-10
    return dict(x_0=x0, t_surface=-us, x_surface=xs, t_e=-u, proper_e=-RED*u)


def frequency(H, tr):
    if tr == inf:
        return 0.0
    # d tau_emit / d tau_receive, without a variational or optical transport ODE.
    h = 0.0001
    a, b, c, d = (route(H,tr+j*h)['proper_e'] for j in (-2,-1,1,2))
    return (a-8*b+8*c-d)/(12*h)


def check_table():
    with (ROOT/'data'/'pocket.csv').open() as stream:
        rows = [{k:float(v) for k,v in row.items()} for row in DictReader(stream)]
    expected = {(H,t) for H in range(18,41) for t in TIMES}
    assert len(rows) == len(expected)
    max_time = max_freq = max_mesh = 0.
    for row in rows:
        H, t = row['H'], row['t_r']
        expected.remove((H,t))
        assert row['receiver'] == RECEIVER
        found = route(H,t)
        for key, val in found.items():
            err = abs(val-row[key])
            assert err < 1e-9, (H,t,key,val,row[key])
            max_time = max(max_time,err)
        freq = frequency(H,t)
        err = abs(freq-row['frequency_ratio'])
        assert err < 2e-9 and (t < inf or row['frequency_ratio'] == 0), (H,t,freq,row)
        max_freq = max(max_freq,err)
        if H == 24:
            refined = route(H,t,2560)
            max_mesh = max(max_mesh, *(abs(found[k]-refined[k]) for k in found))
    assert not expected and max_mesh < 1e-9
    assert 0 < frequency(24,0.75) < 1e-6 < frequency(24,0.5) < 1e-4
    print(f'Checked {len(rows)} rays. Max absolute differences: route {max_time:.3g}, '
          f'frequency {max_freq:.3g}, finer grid {max_mesh:.3g}.')


def focus(n):
    # r_s=c=1, k^t(0)=1, (4*pi G/c^4) T_kk = -h_dot / a^2, a(0)=1.
    H = 24
    xd = 0.060
    def h1(t):
        return (smooth(t/DT)-1)/(D0-1.5*t)

    def dh1(t):
        z = t/DT
        return (30*z*z*(1-z)**2/DT+1.5*h1(t))/(D0-1.5*t)

    def h2(t):
        return H*smooth(t/DT-1)

    def dh2(t):
        z = t/DT-1
        return H*30*z*z*(1-z)**2/DT

    def scale(t):
        return exp(H*DT*integral(t/DT-1))

    def area_radius(t):
        return scale(t)*integrate(lambda u,x: -1/scale(u), DT, t, xd, n)

    x0 = core_start(xd, n)
    D = 1+x0/D0
    d = D/x0
    ta = zero(dh1, 0, DT/2)
    ts = zero(lambda t: h2(t)*area_radius(t)-1, DT, 2*DT)
    # Propagate scale, physical radius and the two flux integrals directly.
    a, r, ell, net, neg, weighted = 1., x0, 0., 0., 0., 0.
    for lo, hi, h, dh in [(0,ta,h1,dh1),(ta,DT,h1,dh1),(DT,ts,h2,dh2)]:
        step = (hi-lo)/n
        for i in range(n):
            t = lo+i*step
            am = advance(lambda u,b:h(u)*b,t,a,step/2)
            rm = advance(lambda u,b:h(u)*b-1,t,r,step/2)
            af = advance(lambda u,b:h(u)*b,t,a,step)
            rf = advance(lambda u,b:h(u)*b-1,t,r,step)
            f0, fm, ff = dh(t)/a, dh(t+step/2)/am, dh(t+step)/af
            inc = step*(f0+4*fm+ff)/6
            weighted += step*(f0*r+4*fm*rm+ff*rf)/6
            net += inc
            if lo > 0:
                ell += step*(a+4*am+af)/6
                neg += inc
            r, a = rf, af
        if hi == DT:
            assert abs(r-xd) < 2e-10
            a_delta = a
    # The second stage dominates. Solve for the maximum of h_dot / a^2.
    z = zero(lambda z: 2*z-1+H*DT*z*(1-z)*smooth(z), 0, 1)
    tm = (1+z)*DT
    assert tm < ts
    K = sqrt(dh2(tm))/(a_delta*scale(tm))
    assert (1.875/DT)/(D0-1.5*DT)/a_delta**2 < K*K
    assert abs(r-area_radius(ts)) < 2e-10 and abs(weighted-D) < 2e-8
    assert K > d and K*tanh(K*ell) >= d and neg > net >= K*atanh(d/K) > d
    return dict(x0=x0, D=D, d=d, ta=ta, ts=ts, r=r, K=K, ell=ell,
                ell_min=atanh(d/K)/K, net=net, neg=neg, weighted=weighted, bound=K*atanh(d/K))


def check_focus():
    one, two = focus(128), focus(256)
    assert max(abs(one[k]-two[k]) for k in one) < 2e-8
    # Exact saturation for a constant negative stress on one null ray.
    d, K = two['d'], two['K']
    z = atanh(d/K)/K
    assert abs(K*sinh(K*z)-d*cosh(K*z)) < 1e-12
    assert abs(cosh(K*z)-d/K*sinh(K*z)-sqrt(1-(d/K)**2)) < 1e-12
    assert abs(z*K*K-two['bound']) < 1e-12
    print('Core focus:', ' '.join(f'{k}={v:.10g}' for k,v in two.items()))


if __name__ == '__main__':
    check_focus()
    check_table()
