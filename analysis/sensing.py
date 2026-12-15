"""Finite bounds for a comparison profile and the time exponent. No PDE data."""
import csv
import math
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def probability(angle):
    return .5 + .5 * math.sin(min(2 * angle, math.pi / 2))


def bounds(length, portion, alpha, gain):
    """Equations (30)-(32), U/S=exp(L z), M0/S=Ds/S=exp(alpha L)."""
    assert length >= 2 and 0 < portion < 1 and alpha >= 0 and gain >= 0
    width = max(0., portion - alpha)
    u = min(length * width, math.log(2))
    integral = width + (math.expm1(u) - 2*u) / length
    exact = probability(gain * max(0., integral))
    # log(1+2L exp(2 alpha L)) evaluated without overflow
    logscale = math.log(2*length)
    h0 = max(0., width - logscale/(2*length))
    h1 = max(0., h0 - math.log1p(math.exp(-logscale-2*alpha*length))/(2*length))
    g0 = min(gain, math.pi/(4*h0)) if h0 else gain
    low = probability(g0 * max(0., h0-1/(2*length)))
    high = min(exact, probability(gain*h1))
    return dict(L=length, portion=portion, alpha=alpha, gain_pi=gain/math.pi,
                exact_pointwise=exact, lower_L2=low, upper_L2=high,
                limit=probability(gain*width))


def clock(N):
    assert N > 1
    return .5 * math.log(N) - (1 - N**-2) / 4


def build():
    rows = [bounds(L, i/100, j/1000, g*math.pi)
            for L in [8,16,32,64,128,256,512]
            for j in (0,125,250,375,500)
            for g in (.25,.5,1,2)
            for i in range(5,96)]
    with (ROOT/'data/sensing.csv').open('w',encoding='utf-8',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=rows[0],lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)
    print(len(rows),'profiles. G(2) =',clock(2))
    print(bounds(64,.25,.125,math.pi))


if __name__=='__main__':
    build()
