"""Verify the 3C 273 strip certificates without the optimizer or an angular grid."""
import csv
from decimal import Decimal, localcontext
from fractions import Fraction as F
from math import hypot, isclose
from pathlib import Path


DATA = Path(__file__).resolve().parents[1] / 'data'


def read(name):
    with (DATA / name).open(encoding='utf-8', newline='') as stream:
        return list(csv.DictReader(stream))


def samples(obs, points):
    # The global index counts only 5000–7000 Å spectra, starting at zero.
    ids = set(range(len(obs)))
    groups = {'all': ids}
    for cycle in range(1, 11):
        members = {i for i in ids if int(obs[i]['cycle']) == cycle}
        groups[f'cycle{cycle}'] = members
        groups[f'omit{cycle}'] = ids - members
    groups['late'] = ids - groups['cycle1'] - groups['cycle2']
    groups['precise'] = {i for i in ids if points[i][2] <= F(1, 20)}
    groups['quiet'] = {i for i in groups['precise'] if sum(v*v for v in points[i][:2]) <= F(1, 4)}
    groups['march'] = {i for i in ids if '2010-03-15' <= obs[i]['date'] <= '2010-03-21'}
    first = {}
    for i in sorted(ids, key=lambda j: F(obs[j]['jd'])):
        first.setdefault(obs[i]['date'], i)
    groups['daily'] = set(first.values())
    assert [len(groups[k]) for k in ('all', 'late', 'precise', 'quiet', 'march', 'daily')] == [
        389, 297, 355, 335, 13, 379]
    return groups


def residual(obs, ids):
    # Independent weighted scatter via raw moments and its smaller eigenvalue.
    with localcontext() as ctx:
        ctx.prec = 54
        s = sx = sy = sxx = sxy = syy = Decimal(0)
        for i in ids:
            r = obs[i]
            x, y = Decimal(r['q'])*100, Decimal(r['u'])*100
            w = 1 / Decimal(r['p_err_pct'])**2
            s += w
            sx += w*x
            sy += w*y
            sxx += w*x*x
            sxy += w*x*y
            syy += w*y*y
        xx, yy, xy = sxx - sx*sx/s, syy - sy*sy/s, sxy - sx*sy/s
        trace, det = xx + yy, xx*yy - xy*xy
        return float(2*det / (trace + (trace**2 - 4*det).sqrt()))


def verify(row, points, ids):
    assert len(ids) == int(row['n'])
    scaled = row['mode'] == 'scaled'
    weights = {i: points[i][2] if scaled else F(1) for i in ids}
    assert min(weights.values()) > 0
    a, b, c = (int(row[key]) for key in ('a', 'b', 'c'))
    h = F(int(row['h']), 10**16)
    assert c > 0 and a*a + b*b > 0
    square = F(c*c, a*a + b*b)

    # Sufficiency: every point is inside the stated closed strip. No rounding.
    contacts = set()
    for i in ids:
        x, y, _ = points[i]
        err = abs(a*x + b*y - h)
        assert err <= c*weights[i], (row['sample'], row['mode'], i)
        if err == c*weights[i]:
            contacts.add(i)

    # Necessity: for any unit normal n and admissible radius r, every pair
    # v=(p_i-p_j)/(w_i+w_j) satisfies n·v <= r, as does its convex hull.
    polygon = []
    for word in row['pairs'].split():
        i, j = map(int, word.split('/'))
        assert i != j and i in ids and j in ids
        z = weights[i] + weights[j]
        polygon.append(tuple((points[i][k] - points[j][k])/z for k in (0, 1)))
    vertices = set(polygon)
    assert len(vertices) == len(polygon) >= 4
    assert vertices == {(-x, -y) for x, y in vertices}

    # Each consecutive side must support the polygon with all other vertices
    # strictly on the left. Then a centred disk fits iff it fits each half-plane.
    distances = []
    for v, w in zip(polygon, polygon[1:] + polygon[:1]):
        dx, dy = w[0] - v[0], w[1] - v[1]
        bound = dy*v[0] - dx*v[1]
        assert bound > 0
        assert all(dy*x - dx*y < bound for x, y in vertices - {v, w})
        distances.append(bound**2 / (dx**2 + dy**2))
    assert min(distances) == square
    assert max(a*x + b*y for x, y in vertices) == c

    # Floating point columns are for display only.
    norm = hypot(a, b)
    for key, expected in zip(('radius', 'nx', 'ny', 'offset'),
                             (c/norm, a/norm, b/norm, float(h)/norm)):
        assert isclose(float(row[key]), expected, rel_tol=1e-13, abs_tol=1e-15)
    return contacts


def main():
    obs = [r for r in read('stokes-observed.csv') if r['band'] == '5000-7000']
    assert len(obs) == 389 and all(F(r['jd']) < F(s['jd']) for r, s in zip(obs, obs[1:]))
    points = [(100*F(r['q']), 100*F(r['u']), F(r['p_err_pct'])) for r in obs]
    groups = samples(obs, points)
    certs = read('stokes.csv')
    lookup = {(r['sample'], r['mode']): r for r in certs}
    assert len(certs) == len(lookup) == 2*len(groups) == 52
    for sample, ids in groups.items():
        statistic = residual(obs, ids)
        for mode in ('uniform', 'scaled'):
            row = lookup[sample, mode]
            active = verify(row, points, ids)
            assert isclose(float(row['residual']), statistic, rel_tol=1e-12)
            if sample == 'march':
                assert active == {55, 57, 64}
            if sample == 'all':
                assert active == {2, 55, 300 if mode == 'uniform' else 57}
                print(mode, row['radius'], [(i, obs[i]['date'], obs[i]['ut']) for i in sorted(active)])
    print('OK: 389 spectra, 52 exact feasibility and polygon bounds')


if __name__ == '__main__':
    main()
