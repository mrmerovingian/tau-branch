"""Exact common-shape tolerance for same-UT-date pairs, allowing log-linear tilt."""
import csv
import sys
from collections import defaultdict
from datetime import datetime
from fractions import Fraction as F
from itertools import combinations
from math import log
from pathlib import Path

sys.dont_write_bytecode = True
if __package__:
    from .continuum import CASES, windows
else:
    from continuum import CASES, windows

DATA = Path(__file__).resolve().parents[1] / 'data'
UNIT = 10**9  # units of 10^-9 percentage points


def read(name):
    with (DATA/(name+'.csv')).open() as src:
        return list(csv.DictReader(src))


def intervals(x, ratios):
    """Clear all weights and compare rational powers instead of logarithms."""
    z = list(map(log, ratios))
    triples = []
    for i, j, k in combinations(range(5), 3):
        w = F(x[k]-x[j], x[k]-x[i])
        a, n = w.numerator, w.denominator
        p = ratios[i]**a * ratios[k]**(n-a) / ratios[j]**n
        if p < 1:
            p = 1/p
        # Only the initial candidate uses floating point.
        estimate = abs(w*(z[i]-z[k])+z[k]-z[j])
        triples.append((estimate, f'{i+1}{j+1}{k+1}', p, 2*n))

    def compare(level, triple):
        _, _, p, exponent = triple
        return (p.numerator*(100*UNIT-level)**exponent -
                p.denominator*(100*UNIT+level)**exponent)

    candidate = max(triples)
    lo, hi = 0, 100*UNIT
    while hi-lo > 1:
        mid = (lo+hi)//2
        if compare(mid, candidate) > 0:
            lo = mid
        else:
            hi = mid
    # All 80 cases have one strictly separated maximizer.
    assert compare(lo, candidate) > 0 and compare(hi, candidate) < 0
    assert all(compare(lo, triple) < 0 for triple in triples if triple != candidate)
    return candidate[1], f'{lo//UNIT}.{lo%UNIT:09d}', f'{hi//UNIT}.{hi%UNIT:09d}'


def rows():
    groups = defaultdict(list)
    for r in read('stokes-flux'):
        groups[r['date']].append(r)
    assert len(groups) == 290 and max(map(len, groups.values())) == 2
    pairs = {d: sorted(g, key=lambda r: r['ut']) for d,g in groups.items() if len(g) == 2}
    assert len(pairs) == 8
    flux = {(r['mask'], r['idx']): [F(r['I'+j]) for j in '12345'] for r in read('continuum')}
    for mask, case in CASES.items():
        # Twice the midpoint of the two outermost retained edges of each band.
        x = [v[0][0]+v[-1][1] for v in windows(*case)]
        for day, (a,b) in sorted(pairs.items()):
            start, finish = (datetime.strptime(r['ut'], '%H:%M:%S') for r in (a,b))
            seconds = (finish-start).seconds
            i, j = a['idx'], b['idx']
            ratio = [v/u for u,v in zip(flux[mask,i], flux[mask,j])]
            bands, low, high = intervals(x, ratio)
            yield (mask, day, i, j, seconds, a['aperture'], b['aperture'],
                   a['airmass'], b['airmass'], bands, low, high)


if __name__ == '__main__':
    output = list(rows())
    assert len(output) == 80
    with (DATA/'pairs.csv').open('w', newline='') as out:
        w = csv.writer(out, lineterminator='\n')
        w.writerow('mask date first second seconds aperture1 aperture2 airmass1 airmass2 bands lower upper'.split())
        w.writerows(output)
    for mask in CASES:
        group = [r for r in output if r[0] == mask]
        print(mask, min(r[-2] for r in group), max(r[-1] for r in group))
