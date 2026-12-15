"""Exact affine-drift check by two eliminations of interval constraints.

Use only catalogue rows and the two result tables, without the four-point
determinants or the general-position assumption of the search.
"""
import csv
from collections import Counter, defaultdict
from fractions import Fraction as Q
from itertools import combinations
from math import lcm
from pathlib import Path


DATA = Path(__file__).resolve().parents[1] / 'data'
BUDGETS = (10, 15, 20, 25, 30, 40, 50)


def read(name):
    with (DATA / (name + '.csv')).open() as stream:
        return list(csv.DictReader(stream))


def indexed(name, level):
    table = {}
    for row in read(name):
        key = int(row['first']), int(row['second']), row[level]
        assert key not in table, key
        table[key] = row
    return table


def catalogue():
    target, stars = read('dense-observed'), read('rapid-controls')
    by_id = {r['expid']: r for r in target}
    assert len(by_id) == len(target) == 1190 and len(stars) == 8593
    groups = defaultdict(list)
    controls = defaultdict(dict)
    for i, r in enumerate(target):
        groups[int(Q(r['mjd'])), r['band']].append(i)
    for r in stars:
        epoch, oid = r['expid'], r['oid']
        assert by_id[epoch]['band'] == r['band'] and by_id[epoch]['oid'] != oid
        assert oid not in controls[epoch]
        controls[epoch][oid] = r
    # Independent integer scales for each affine coordinate and magnitude.
    scales = {}
    for field in ('ra', 'dec', 'mag'):
        column = [(r, Q(r[field])) for r in target + stars]
        scales[field] = lcm(1000, *(q.denominator for _, q in column))
        for r, q in column:
            r[field] = q.numerator * (scales[field] // q.denominator)
    pairs = [pair for group in groups.values() for pair in combinations(group, 2)]
    assert len(pairs) == 632
    return target, controls, pairs, scales['mag']


def projected(a, b, controls):
    """Project the control stars onto the offset relative to the target.

    Measure x,y from the first target position and subtract the observed
    target difference from every star difference. A feasible plane satisfies
    |x*p + y*q + c - d| <= e, with |c + delta| <= e for the target itself.
    """
    left, right = controls[a['expid']], controls[b['expid']]
    common = left.keys() & right.keys()
    assert 8 <= len(common) <= 17
    shift = b['mag'] - a['mag']
    rows = []
    for oid in common:
        r = left[oid]
        rows.append((r['ra'] - a['ra'], r['dec'] - a['dec'], 1,
                     right[oid]['mag'] - r['mag'] - shift, 1))

    # Eliminate p by pairwise overlap of its closed intervals. For intervals
    # on the line, this is necessary and sufficient for a common point.
    slopes = [(y, c, d, w) for x, y, c, d, w in rows if not x]
    for (x, y, c, d, w), (u, v, f, k, t) in combinations([r for r in rows if r[0]], 2):
        slopes.append((u*y-x*v, u*c-x*f, u*d-x*k, abs(u)*w+abs(x)*t))

    # Repeat for q. The remaining strips are |C*c - D| <= e*W, C >= 0.
    strips = [(c, d, w) if c >= 0 else (-c, -d, w) for y, c, d, w in slopes if not y]
    for (y, c, d, w), (v, f, k, t) in combinations([r for r in slopes if r[0]], 2):
        C, D = v*c-y*f, v*d-y*k
        W = abs(v)*w + abs(y)*t
        strips.append((C, D, W) if C >= 0 else (-C, -D, W))
    assert strips and all(C >= 0 and W > 0 for C, _, W in strips)
    return strips


def offset_range(strips, budget, unit):
    """Return projected offsets in magnitudes and whether the budget is tight."""
    e = budget * unit
    n, d = e.numerator, e.denominator
    tight = False
    lo = hi = None
    for C, D, W in strips:
        mid, width = D*d, W*n
        if C == 0:
            assert abs(mid) <= width
            tight |= abs(mid) == width
            continue
        if lo is None or (mid-width)*lo[1] > lo[0]*C:
            lo = mid-width, C
        if hi is None or (mid+width)*hi[1] < hi[0]*C:
            hi = mid+width, C
    lower = Q(lo[0], lo[1]*d*unit)
    upper = Q(hi[0], hi[1]*d*unit)
    assert lower <= upper
    # Every nonconstant interval grows strictly at both ends with the budget.
    # At a singleton or a tight constant strip, any decrease is impossible.
    return lower, upper, tight or lower == upper


def full_radius(strips, control, unit):
    # Under delta=0, add [-e,e] for c. This interval must intersect each strip
    # separately, in addition to simultaneous feasibility of all controls.
    q = control * unit
    n, d = q.numerator, q.denominator
    for C, D, W in strips:
        if abs(D)*d > n*(W+C):
            n, d = abs(D), W+C
    return Q(n, d*unit)


def main():
    target, controls, pairs, unit = catalogue()
    report = indexed('gradient', 'mmag')
    exact = indexed('gradient-exact', 'level')
    counts = Counter()
    for i, j in pairs:
        strips = projected(target[i], target[j], controls)
        radii = exact.pop((i, j, 'radius'))
        control, full = Q(radii['left']), Q(radii['right'])
        assert 0 <= control <= full
        assert offset_range(strips, control, unit)[2], (i, j, 'control minimum')
        assert full_radius(strips, control, unit) == full, (i, j, 'full minimum')
        for mmag in BUDGETS:
            key = i, j, str(mmag)
            row = report.pop(key)
            assert float(row['control']) == float(control) and float(row['full']) == float(full), key
            e = Q(mmag, 1000)
            if e < control:
                status = 'infeasible'
                assert not row['lo'] and not row['hi'] and key not in exact, key
            else:
                left, right, _ = offset_range(strips, e, unit)
                lo, hi = -right-e, -left+e
                proof = exact.pop(key)
                assert (Q(proof['left']), Q(proof['right'])) == (lo, hi), key
                assert (float(row['lo']), float(row['hi'])) == (float(lo), float(hi)), key
                assert (lo <= 0 <= hi) == (e >= full), key
                status = 'compatible' if lo <= 0 <= hi else 'change'
            assert row['status'] == status, key
            counts[status] += 1
    assert not report and not exact
    assert counts == {'compatible': 3019, 'change': 81, 'infeasible': 1324}
    print('OK: 632 pairs, 1264 exact minima, 3100 exact intervals, 4424 classifications')


if __name__ == '__main__':
    main()
