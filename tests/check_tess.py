"""Independent exact reconstruction of the 24 h TESS phase tests from individual frames."""
import csv
from collections import defaultdict
from fractions import Fraction as Q
from pathlib import Path


DATA = Path(__file__).resolve().parents[1] / 'data'
TICK = 10**10  # integer ticks per second
CELL = 300*TICK
SECTORS = {46: (420, 2), 91: (220, 5)}  # half the exposure + 120 s, min count
RATIOS = (Q(101, 100), Q(102, 100))
MASKS = ('zero', 'default')


def read(name):
    with (DATA / (name + '.csv')).open(newline='') as f:
        return list(csv.DictReader(f))


def exposures():
    """Assign each exposure to every compatible transition on the 300 s lattice."""
    bins = defaultdict(lambda: ([], []))
    images, clocks = set(), set()
    for r in read('tess'):
        sector, flag = int(r['sector']), int(r['quality'])
        t = (Q(r['hjd'])-2458000)*86400*TICK
        flux = Q(r['flux'])*10**15
        assert t.denominator == flux.denominator == 1 and flux > 0
        assert Q(r['flux_err']) > 0 and flag >= 0
        assert r['image_id'] not in images and (sector, t) not in clocks
        images.add(r['image_id'])
        clocks.add((sector, t))
        guard = SECTORS[sector][0]*TICK
        # For boundary b=300*k, the union of both windows has
        # -1800 <= t-b <= 2100. Both endpoints are included.
        cell = int(t)//CELL
        for k in range(cell-7, cell+7):
            dt = int(t) - k*CELL
            if -1800*TICK <= dt <= -guard:
                side = 0
            elif CELL+guard <= dt <= 2100*TICK:
                side = 1
            else:
                continue
            bins[sector, 'default', k][side].append(int(flux))
            if flag == 0:
                bins[sector, 'zero', k][side].append(int(flux))
    assert len(images) == 10088
    return bins


def phase_ratios():
    groups = defaultdict(list)
    for (sector, mask, k), (before, after) in exposures().items():
        if min(len(before), len(after)) < SECTORS[sector][1]:
            continue
        ratio = Q(sum(after)*len(before), sum(before)*len(after))
        # One transition belongs to two possible starting phases, 12 h apart.
        i = k % 144
        for phase in (i, i+144):
            n = (k-phase)//144
            assert 300*k == 300*phase+43200*n
            groups[sector, mask, phase].append(ratio if n % 2 == 0 else 1/ratio)
    assert len(groups) == 2*2*288
    return {key: sorted(values) for key, values in groups.items()}


def required(q):
    return (3*len(q)+3)//4


def high(q):
    return q[len(q)-required(q)]


def compatible(q, factor, level=Q(1)):
    return sum(level/factor <= value <= level*factor for value in q)


def check_table(groups):
    remaining = set(groups)
    tolerance = Q(1, 10**10)
    smallest = {(mask, factor): Q(1) for mask in MASKS for factor in RATIOS}
    for r in read('tess-limits'):
        key = (int(r['sector']), r['mask'], int(r['i']))
        remaining.remove(key)
        q = groups[key]
        assert len(q) == int(r['pairs']) and q
        assert abs(q[required(q)-1] - Q(r['lo'])) <= tolerance, key
        assert abs(high(q) - Q(r['hi'])) <= tolerance, key
        for field, factor in zip(('within1', 'within2'), RATIOS):
            hits = compatible(q, factor)
            assert hits == int(r[field]) and hits >= required(q), (key, field)
            k = r['mask'], factor
            smallest[k] = min(smallest[k], Q(hits, len(q)))
    assert not remaining
    for mask in MASKS:
        print(mask, 'zero-amplitude minimum fractions:',
              *(smallest[mask, factor] for factor in RATIOS))


def check_joint(groups):
    expected = {'zero': (90, 97, 197), 'default': (20, 96, 196)}
    for mask in MASKS:
        def joint(i):
            return min(high(groups[s, mask, i]) for s in SECTORS)

        phase = max(range(288), key=joint)
        best = joint(phase)
        assert phase == expected[mask][0]
        for factor, rounded in zip(RATIOS, expected[mask][1:]):
            # Outward rounding of a fractional flux increment to 0.01 percent.
            increment = factor*best-1
            assert rounded-1 < 10000*increment <= rounded
            # Check both ends of the allowed interval for the same ratios.
            # This shows attainment in the count test, not a physical detection.
            for s in SECTORS:
                q = groups[s, mask, phase]
                assert compatible(q, factor, level=1+increment) >= required(q)
            print(mask, 'phase', phase, 'joint hi', float(best),
                  'upper %', float(100*increment), 'outward %', rounded/100)


if __name__ == '__main__':
    ratios = phase_ratios()
    check_table(ratios)
    check_joint(ratios)
    print('OK:', len(ratios), 'TESS cells and both joint bounds per quality mask.')
