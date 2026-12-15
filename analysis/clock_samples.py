"""Offline traces and first contact times for the two-clock experiment."""
from pathlib import Path
import csv
import json
from math import log, sqrt, fsum

ROOT = Path(__file__).resolve().parents[1]
AMPLITUDES = (.005, .01, .02, .04, .06, .065, .08, .1, .105)


def bisect(fn, lo, hi):
    assert fn(lo) < 0 < fn(hi)
    for _ in range(60):
        x = (lo + hi)/2
        if fn(x) > 0:
            hi = x
        else:
            lo = x
    return (lo + hi)/2


def x(r, b, c):
    return fsum(log(abs(r-z))/(1/z-3*z/7) for z in (b, c, -b-c))


def contact(a):
    # The exterior is exactly vacuum until first contact. After contact
    # this function makes no prediction about the measured waveform.
    edge = bisect(lambda r: x(r,1,2)-x(1.5,1,2)-.1, 1.5, 1.55)
    eta = (14*log(3)-19*log(2))/16
    mass = 3/7+10*.983380812912726*a*a/1.206900322437876**2
    f = lambda r: 1-2*mass/r-r*r/7
    b = bisect(f, .8, edge)
    c = bisect(lambda t: -f(t), edge, 2.1)
    gap = x(edge,b,c)-2*eta/(3*c/7-1/c)
    if gap <= 0:
        return gap, None
    r = bisect(lambda t: gap-x(t,b,c), c+1e-7, 100)
    step = sqrt(r-c)/1024
    def integrand(j):
        t = c+(j*step)**2
        return 2*sqrt(7*t/((t-b)*(t+b+c)))
    tau = step*fsum(integrand(j)*(1 if j in (0,1024) else 4 if j%2 else 2)
                    for j in range(1025))/3
    return gap, tau


def main():
    samples = []
    with (ROOT/'data/clock-tracks.csv').open(encoding='utf-8') as file:
        rows = [r for r in csv.DictReader(file) if r['profile']=='single' and r['N']=='2048']
    for a in AMPLITUDES:
        gap, tau = contact(a)
        item = dict(a=a, delta=round(gap, 10), first=round(tau, 10) if tau else None)
        for d in ('in','out'):
            track = [r for r in rows if r['direction']==d and float(r['A'])==a]
            assert [int(r['i']) for r in track] == list(range(257))
            item[d] = [round(float(r['phi_over_A']),10) for r in track]
        assert (tau is None or tau > 5.00495553) == (max(map(abs,item['out']))==0)
        samples.append(item)
    assert abs(samples[-2]['first']-8.10568771)<1e-7 and samples[-1]['first'] is None
    (ROOT/'assets/clock-samples.js').write_text(
        '// From data/clock-tracks.csv and the vacuum contact formula, analysis/clock_samples.py\n'
        'window.clockSamples='+json.dumps(samples,separators=(',',':'),allow_nan=False)+';\n',
        encoding='utf-8')


if __name__=='__main__':
    main()
