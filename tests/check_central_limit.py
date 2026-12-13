"""Check the static comparison constants, wave-operator identity, and CSV."""
import csv
import math
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/'analysis'))
from central_limit import certify, DATA, POINTS


def check():
    certify()
    k = 2.13
    f = lambda r: 1-k/r+k/r**4
    lo, hi = 1.5, 1.51
    for _ in range(64):
        mid = (lo+hi)/2
        if f(mid) > 0:
            lo = mid
        else:
            hi = mid
    gamma = k*(2/lo**5-.5/lo**2)
    assert .08231 < gamma < .08232
    # Integrate f/2 and the surface clock independently in advanced time.
    # Stop while the two differences of radii are well resolved.
    def rates(z):
        a, b, y = z
        return b*(1-b), k*(.5/a**2-2/a**5)*b, f(y)/2
    def shift(z, w, h):
        return tuple(t+h*u for t, u in zip(z, w))
    dt = 1/256
    z = 1., 1., 1.59
    for j in range(128*256):
        a, b, y = z
        decay = math.exp(-gamma*j*dt)
        assert 0 < y-lo < .25*decay and 0 < lo-a < decay/gamma
        assert abs(f(a)-b*(2-b)) < 2e-9
        assert 0 < b <= decay
        # Static Weyl curvature from f versus the reduced wave potential.
        q = k*(y**-3-5*y**-6)
        fp = k*(y**-2-4*y**-5)
        fpp = k*(-2*y**-3+20*y**-6)
        weyl = (y*y*fpp-2*y*fp+2*f(y)-2)**2/(3*y**4)
        assert abs(weyl-192*(q/4)**2) < 1e-13
        p = rates(z)
        u = rates(shift(z, p, dt/2))
        v = rates(shift(z, u, dt/2))
        w = rates(shift(z, v, dt))
        z = shift(z, [a1+2*a2+2*a3+a4 for a1,a2,a3,a4 in zip(p,u,v,w)], dt/6)
    with (DATA/'long-tail.csv').open() as stream:
        original = {(r['model'], int(r['v'])): float(r['inner_v'])
                    for r in csv.DictReader(stream) if float(r['h']) == .05}
    with (DATA/'central-limit.csv').open() as stream:
        rows = list(csv.DictReader(stream))
    assert tuple(int(r['v']) for r in rows) == POINTS
    for row in rows:
        v = int(row['v'])
        base = -.08231*v/math.log(10)
        for key, coefficient in [('psi', 43), ('field', 45)]:
            delta = float(row[f'log10_{key}_bound'])-base-math.log10(coefficient)
            assert -1e-12 <= delta <= 1.0001e-8
        for model in ('directed', 'sheet'):
            y = original[model, v]
            assert float(row[model]) == y
            bound = float(row[model+'_log10_ratio'])
            assert bound < -7 and abs(bound-base-math.log10(45/abs(y))) < 1.0001e-8
    print('Проверены статическая граница, потенциал и девять сравнений для двух источников.')


if __name__ == '__main__':
    check()
