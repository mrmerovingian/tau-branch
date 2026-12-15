"""Numerical illustrations of the three exact metrics. Python standard library."""
import csv
import json
from functools import lru_cache
from math import acosh, atan, atanh, cos, exp, fsum, log, pi, sin, sqrt
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
BETA = .1
NAMES = ('point', 'line', 'plane')


@lru_cache(None)
def gauss(n):
    points = []
    for i in range(n):
        x = cos(pi*(i+.75)/(n+.5))
        for _ in range(16):
            b, c = 1., x
            for j in range(2, n+1):
                b, c = c, ((2*j-1)*x*c-(j-1)*b)/j
            deriv = n*(b-x*c)/(1-x*x)
            dx = c/deriv
            x -= dx
            if abs(dx) < 5e-16:
                break
        points.append((x, 2/((1-x*x)*deriv**2)))
    assert abs(fsum(w for x, w in points)-2)<1e-13
    return points


def integral(fun, start, end, order=48):
    shift, scale = (start+end)/2, (end-start)/2
    return scale*fsum(q*fun(shift+scale*x) for x, q in gauss(order))


def bisect(fn, lo, hi):
    assert fn(lo) < 0 < fn(hi)
    for _ in range(66):
        m = (lo+hi)/2
        if fn(m) < 0:
            lo = m
        else:
            hi = m
    return (lo+hi)/2


def f(w):
    if not w:
        return 1.
    t = sqrt(abs(w))
    return 1-BETA + BETA/2*(3*(atanh(t) if w>0 else atan(t))/t-1/(1-w))


def jprime(w):
    # Compute (f^-4 - 1)/w^2 without cancellation at 0.
    u = f(w)
    ratio = (1-u)/w**2 if abs(w) > .15 else BETA*fsum(
        (j+1)*w**j/(2*j+5) for j in range(24))
    return ratio*(1+u)*(1+u*u)/u**4


def k(z):
    return integral(lambda v: 2*v*jprime(-v*v), 0, z)


K_INF = k(1)+integral(lambda x: 2*x*(f(-1/x**2)**-4-1), 0, 1)
ZH = bisect(lambda z: 1-K_INF+k(z)-1/z**2, .5, 3)
WH = bisect(lambda w: w*(4+integral(jprime,0,w))-1, 0, .25)
EDGE = (9-sqrt(65))/4
PLIM = sqrt(6)*acosh(13/sqrt(65))


def radial(theta):
    return integral(lambda x: sin(x)*sqrt(8*BETA/f(-sin(x)**2/cos(x)**2)),0,theta)


def point(z):
    return radial(atan(z))


def line(z):
    w = WH-z*z
    if w <= 0:
        return -point(sqrt(-w))
    return integral(lambda v: sqrt(2*BETA/(f(v)*(1-v)**3)),0,w)


def plane(z):
    if z == 0:
        return 0.
    c = bisect(lambda c: sqrt(1-c*c)-z*((2+2*c*c)/3-3*c), -1, EDGE)
    return PLIM-sqrt(6)*acosh((9-4*c)/sqrt(65))


def mean(d, profile, order):
    # Uniform 4-ball of radius 1/8 at (s,x,y)=(1,0,0).
    # Integrate the d longitudinal coordinates exactly, and normalize.
    w, total = [], []
    for x, a in gauss(order):
        t = pi*x/2
        for u, b in gauss(order):
            theta = pi*(u+1)/4
            weight = a*b*cos(t)**4*sin(theta)**(2-d)*cos(theta)**(1+d)
            z = cos(t)*sin(theta)/(8+sin(t))
            total.append(weight)
            w.append(weight*profile(z))
    return fsum(w)/fsum(total)


def clocks():
    """Transit times and the initial volume still inside the horizon."""
    def travel_per_log(z):
        w = -z*z
        u = f(w)
        loss = (1-u)/z**2 if z > .35 else BETA*z*z*fsum(
            (j+1)*w**j/(2*j+5) for j in range(24))
        return 1/sqrt((1+u)*loss+u*u*(1-K_INF+k(z)))

    def volume(z):
        return integral(lambda v: (v*f(-v*v))**2,0,z)

    total = volume(ZH)
    step = log(10)/32
    rows = []
    tau = 0.
    rate = sqrt(1-K_INF)
    with (ROOT/'data/phase-clocks.csv').open('w',newline='',encoding='utf-8') as file:
        post = csv.writer(file,lineterminator='\n')
        post.writerow(['log10_ratio','z0','time','volume_fraction'])
        for j in range(193):
            if j:
                tau += integral(lambda x: travel_per_log(ZH*exp(-x)),(j-1)*step,j*step,8)
            z0 = ZH*10**(-j/32)
            fraction = volume(z0)/total
            post.writerow([j/32,z0,tau,fraction])
            rows.append([z0,tau,fraction])
    constant = integral(lambda x: (travel_per_log(ZH*x)-1/rate)/x,0,1)
    coeff = (ZH*exp(rate*constant))**3/(3*total)
    assert abs(tau-6*log(10)/rate-constant)<2e-12
    assert abs(fraction*exp(3*rate*tau)-coeff)<2e-11
    print('rate',rate,'time offset',constant,'volume prefactor',coeff)
    return dict(rate=rate,constant=constant,coeff=coeff,rows=rows)


def main():
    summary = {}
    with (ROOT/'data/phase-strata.csv').open('w', newline='', encoding='utf-8') as file:
        post = csv.writer(file, lineterminator='\n')
        post.writerow(['geometry','z','field','limit','axis','normalized'])
        for d, (name, field, limit) in enumerate(zip(
                NAMES,(point,line,plane),(radial(pi/2),-radial(pi/2),PLIM))):
            axis = field(0)
            def ratio(z):
                return (field(z)-limit)/(axis-limit)
            values = []
            for i in range(513):
                z = i/8
                p = field(z)
                normalized = (p-limit)/(axis-limit)
                post.writerow([name,z,p,limit,axis,normalized])
                values.append(round(normalized,12))
            m0, m1 = (mean(d, ratio, n) for n in (20, 32))
            if abs(m0-m1)>1e-11 or not (0 < m1 < 1):
                raise ValueError((name,m0,m1))
            summary[name] = dict(d=d,axis=axis,limit=limit,mean=m1,profile=values)
            print(name,'axis',axis,'limit',limit,'mean ratio',m1,'change',abs(m0-m1))
    summary['clocks'] = clocks()
    print('K_inf',K_INF,'z_h',ZH,'w_h',WH,'c*',EDGE)
    (ROOT/'assets/strata-samples.js').write_text(
        '// Generated by analysis/phase_strata.py\nwindow.phaseStrata='
        + json.dumps(summary,separators=(',',':'),allow_nan=False)+';\n',encoding='utf-8')


if __name__ == '__main__':
    main()
