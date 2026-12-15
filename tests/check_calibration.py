"""Check the calibration bounds and every witness directly against the two input tables."""
from collections import defaultdict
from fractions import Fraction as Q

from check_masking import STEP, read, verify_case
from check_tilt import UNIT, geometry, log


MASKS = {'raw', 'air', 'agn', 'both', 'hb', 'o2b',
         'shift_raw', 'shift_air', 'shift_agn', 'shift_both'}
RUN_MASKS = {'raw', 'both', 'shift_both'}
DRIFTS = {-1: 'centre', 2: 'drift2', 5: 'drift5'}
TILT_STEP = Q(1, 10**6)  # percentage points


def inputs():
    standards = read('standards')
    indices = {r['idx'] for r in standards}
    assert len(indices) == len(standards) == 298
    clean = [r for r in standards if not r['flag']]
    samples = {
        'clean': {r['idx'] for r in clean},
        'slit': {r['idx'] for r in clean if r['aperture'] == '5'
                 and int(r['cycle']) >= 3 and Q(r['airmass']) <= Q(3, 2)},
    }
    runs = defaultdict(set)
    for r in clean:
        samples.setdefault(r['telescope'], set()).add(r['idx'])
        runs['run-{run}-{telescope}-{aperture}'.format(**r)].add(r['idx'])
    assert {name: len(ids) for name, ids in samples.items()} == {
        'clean': 294, 'slit': 157, 'Kuiper': 159, 'Bok': 135}
    samples.update((name, ids) for name, ids in runs.items() if len(ids) >= 3)
    assert len(samples) == 54
    cases = {(mask, name): ids for name, ids in samples.items()
             for mask in (MASKS if name in ('clean', 'slit') else RUN_MASKS)}
    assert len(cases) == 176

    flux = defaultdict(dict)
    for r in read('continuum'):
        block = flux[r['mask']]
        assert r['idx'] not in block
        block[r['idx']] = {j: Q(r['I'+j]) for j in '12345'}
    assert flux.keys() == MASKS and all(b.keys() == indices for b in flux.values())
    return cases, flux


def curvature_interval(mask, drift, bands, middle, other):
    """Bounds on C(other)-C(middle) minus the worst slope loss, in log units × UNIT."""
    assert len(bands) == 3 and bands[0] < bands[1] < bands[2]
    (x, a), (y, b), (z, c) = (geometry(mask)[int(i)-1] for i in bands)
    w = (z-y)/(z-x)
    assert 0 < w < 1
    left, mid, right = (log(other[i]/middle[i]) for i in bands)
    loss = 2*(w*a + b + (1-w)*c)/2000
    slope = log(1+Q(drift, 100)) if drift > 0 else (0, 0)
    return tuple(w*left[k] + (1-w)*right[k] - mid[1-k] - loss*slope[1-k]
                 for k in (0, 1))


def verify_triple(mask, drift, lower, rows, witnesses):
    if not lower:
        assert not witnesses
        return 0
    assert 0 < lower < 100-TILT_STEP and lower % TILT_STEP == 0
    ids = {r['idx'] for r in witnesses}
    assert len(witnesses) == len(ids) == 3 and ids <= rows.keys()
    threshold = 2*log((100+lower)/(100-lower))[1]
    upper = lower+TILT_STEP
    next_threshold = 2*log((100+upper)/(100-upper))[0]
    upper_gaps = []
    for r in witnesses:
        i = r['idx']
        assert r['group'] == '1' and Q(r['lower']) == lower
        assert {r['first'], r['last']} == ids-{i}
        gaps = [curvature_interval(mask, drift, r['bands'], rows[i], rows[j])
                for j in ids-{i}]
        lo = min(pair[0] for pair in gaps)
        hi = min(pair[1] for pair in gaps)
        assert threshold < lo <= hi, (mask, drift, i)
        upper_gaps.append(hi)
        # The CSV gap is a floating-point diagnostic. It never enters the proof.
        printed = Q(r['gap'])*UNIT
        assert max(abs(lo-printed), abs(hi-printed)) < Q(UNIT, 10**13)
    # The published lower bound is the downward rounding for this particular triple.
    assert min(upper_gaps) < next_threshold
    return 1


def main():
    cases, flux = inputs()
    proofs, triples = defaultdict(dict), defaultdict(list)
    for r in read('calibration-proof'):
        block = proofs[r['mask'], r['sample']]
        point = r['kind'], r['bands'], r['idx']
        assert point not in block
        block[point] = Q(r['first']), Q(r['second'])
    assert proofs.keys() == cases.keys() and sum(map(len, proofs.values())) == 12122
    for r in read('calibration-tilt'):
        triples[r['mask'], r['sample'], int(r['drift'])].append(r)
    assert len(triples) == 197

    narrow = verified = 0
    for r in read('calibration'):
        key = mask, sample = r['mask'], r['sample']
        rows = {i: flux[mask][i] for i in cases.pop(key)}
        width = verify_case(r, rows, proofs.pop(key))
        assert Q(r['lower']) % STEP == width % STEP == 0
        narrow += width == STEP
        for drift, name in DRIFTS.items():
            witnesses = triples.pop((mask, sample, drift), [])
            verified += verify_triple(mask, drift, Q(r[name]), rows, witnesses)
    assert not cases and not proofs and not triples
    assert (narrow, verified) == (140, 197)
    print('OK: 176 calibration intervals, 12122 rational witnesses,',
          verified, 'tilt triples and', 6*verified, 'directed comparisons.')


if __name__ == '__main__':
    main()
