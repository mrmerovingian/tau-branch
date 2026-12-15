"""Verify the nightly affine fits and their weighted dual optima over the rationals."""
import csv
from collections import Counter, defaultdict
from fractions import Fraction as Q
from pathlib import Path


DATA = Path(__file__).resolve().parents[1] / 'data'
PLANES = ('offset', 'ra', 'dec')


def read(name):
    with (DATA / (name + '.csv')).open(newline='') as f:
        for r in csv.DictReader(f):
            assert None not in r and None not in r.values()
            yield r


def measurements():
    """Start from all target visits. Keep every UTC day/filter with at least two."""
    visits, targets = defaultdict(dict), {}
    for r in read('dense-observed'):
        e, t = r['expid'], Q(r['mjd'])
        assert e not in targets and r['catflags'] == '0'
        targets[e] = r
        visits[str(t // 1), r['band']][e] = t
    assert len(targets) == 1190
    nights = {k: tuple(sorted(v, key=v.get)) for k, v in visits.items() if len(v) >= 2}
    assert Counter(map(len, nights.values())) == {2: 194, 3: 55, 4: 8, 5: 21, 6: 1}
    assert all(len(set(visits[k].values())) == len(nights[k]) for k in nights)

    controls = defaultdict(dict)
    for r in read('rapid-controls'):
        e, oid = r['expid'], r['oid']
        assert targets[e]['band'] == r['band'] and targets[e]['oid'] != oid
        assert oid not in controls[e]
        controls[e][oid] = r
    assert controls.keys() == {e for frames in nights.values() for e in frames}
    assert len(controls) == 696 and sum(map(len, controls.values())) == 8593
    for (day, band), frames in nights.items():
        for sample in ('controls', 'all'):
            positions, observed = {}, {}
            for e in frames:
                readings = list(controls[e].values())
                if sample == 'all':
                    readings.append(targets[e])
                for r in readings:
                    oid = r['oid']
                    if oid not in positions:
                        # The position is fixed on the first appearance of this source.
                        positions[oid] = (Q(1), 60*(Q(r['ra'])-187), 60*(Q(r['dec'])-2))
                    mag, error = Q(r['mag']), Q(r['magerr'])
                    assert error > 0 and (e, oid) not in observed
                    observed[e, oid] = mag, error
            for unit in ('mag', 'catalogue'):
                yield (day, band, sample, unit), frames, positions, observed


def case(r):
    return r['mjd'], r['band'], r['sample'], r['unit']


def check(report, cert, frames, positions, observed):
    key = case(report)
    sizes = tuple(int(report[k]) for k in ('frames', 'sources', 'readings'))
    assert sizes == (len(frames), len(positions), len(observed)), key
    radius = Q(report['exact'])
    assert radius > 0 and float(report['radius']) == float(radius), key

    stars = {oid: cert.pop(('star', oid, '')) for oid in positions}
    planes = {frames[0]: (0, 0, 0)}
    for e in frames[1:]:
        planes[e] = tuple(cert.pop((name, e, '')) for name in PLANES)
    weights = {}
    for (kind, e, oid), w in cert.items():
        assert kind == 'weight' and (e, oid) in observed and w != 0, (key, kind, e, oid)
        weights[e, oid] = w

    # Primal: |y - star - plane| <= radius * scale.
    # Dual weights in the CSV act on raw magnitudes, not on y / scale.
    star_sum = dict.fromkeys(stars, Q(0))
    moments = {e: [Q(0)]*3 for e in frames}
    primal = dual = norm = Q(0)
    for (e, oid), (mag, error) in observed.items():
        scale = error if report['unit'] == 'catalogue' else Q(1)
        basis = positions[oid]
        residual = mag - stars[oid] - sum(a*b for a, b in zip(planes[e], basis))
        assert abs(residual) <= radius*scale, (key, e, oid)
        primal = max(primal, abs(residual)/scale)
        w = weights.get((e, oid), Q(0))
        if w:
            assert w*residual == abs(w)*scale*radius, (key, e, oid)
            star_sum[oid] += w
            for j in range(3):
                moments[e][j] += w*basis[j]
            norm += abs(w)*scale
            dual += mag*w

    assert not any(star_sum.values()), key
    # The reference frame's three moments also vanish by the star equations.
    assert all(not any(row) for row in moments.values()), key
    assert norm == 1 and primal == dual == radius, (key, norm, primal, dual, radius)
    return radius


def main():
    reports, proofs = {}, defaultdict(dict)
    for r in read('night-plane'):
        k = case(r)
        assert k not in reports, k
        reports[k] = r
    for r in read('night-proof'):
        k = case(r)
        point = r['type'], r['key'], r['oid']
        assert k in reports and point not in proofs[k], (k, point)
        proofs[k][point] = Q(r['value'])
    assert len(reports) == 1116 and reports.keys() == proofs.keys()
    records = sum(map(len, proofs.values()))
    optima, count = {}, 0
    for k, frames, positions, observed in measurements():
        optima[k] = check(reports.pop(k), proofs.pop(k), frames, positions, observed)
        count += len(observed)
    assert not reports and not proofs and len(optima) == 1116 and count == 35764
    for (day, band, sample, unit), radius in optima.items():
        if sample == 'all':
            assert radius >= optima[day, band, 'controls', unit]
    print('OK:', len(optima), 'exact primal-dual optima,', records,
          'witness entries and', count, 'residual constraints.')


if __name__ == '__main__':
    main()
