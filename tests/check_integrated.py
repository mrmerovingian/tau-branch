"""Independent exact check of the 30 s integrations over complete phase intervals."""
import csv
from collections import defaultdict
from fractions import Fraction as Q
from itertools import combinations, product
from pathlib import Path


DATA = Path(__file__).resolve().parents[1] / 'data'
SECOND = 10**9 * 2**25  # units used for phase endpoints in integrated-cover
HALF = 15 * SECOND
PERIODS = (60, 75, 90, 120, 180, 240, 300, 450, 600, 900, 1200, 1800,
           2700, 3600, 5400, 7200, 10800, 14400, 21600, 43200, 86400)


def read(name):
    with (DATA / (name + '.csv')).open(newline='') as f:
        return list(csv.DictReader(f))


def inputs():
    times, nights = {}, defaultdict(list)
    for r in read('dense-observed'):
        e = r['expid']
        clock = (Q(r['hjd']) - 2458000)*86400*SECOND
        assert e not in times and Q(r['exptime']) == 30 and clock.denominator == 1
        times[e] = int(clock)
        nights[Q(r['mjd']) // 1, r['band']].append(e)
    need = {(i, j, band) for (_, band), ids in nights.items()
            for i, j in combinations(sorted(ids, key=times.get), 2)}
    assert len(times) == 1190 and len(need) == 632
    pairs = {}
    for k, r in enumerate(read('beacon-pairs'), 1):
        i, j = r['first'], r['second']
        need.remove((i, j, r['band']))
        assert times[i] < times[j] and min(Q(r['plus']), Q(r['minus'])) > 0
        # First exposure bright => m_second - m_first > 0.
        pairs[k] = i, j, Q(r['plus'])
        pairs[-k] = j, i, Q(r['minus'])
    assert not need
    return times, pairs


def overlap_range(t, period, jitter, left, right):
    """Integrate the periodic bright indicator by its piecewise linear primitive."""
    half_cycle = period*SECOND // 2

    def primitive(x):
        cycles, rest = divmod(x, 2*half_cycle)
        return cycles*half_cycle + min(rest, half_cycle)

    # Vary the exposure centre relative to phase over the entire closed interval.
    start, end = t-right-jitter*SECOND, t-left+jitter*SECOND
    points = {start, end}
    # A change in slope occurs only when one endpoint crosses a half-cycle.
    for shift in (-HALF, HALF):
        first = -((shift-start) // half_cycle)
        last = (end-shift) // half_cycle
        points.update(k*half_cycle+shift for k in range(first, last+1))
    values = [primitive(x+HALF)-primitive(x-HALF) for x in points]
    assert 0 <= min(values) <= max(values) <= 2*HALF
    return min(values), max(values)


def log_bounds(ratio, terms):
    """ln(ratio) via 2 atanh(z), with a geometric upper bound on the omitted tail."""
    assert ratio >= 1
    z = (ratio-1)/(ratio+1)
    power, lower = z, Q(0)
    for k in range(terms):
        lower += 2*power/(2*k+1)
        power *= z*z
    return lower, lower + 2*power/((2*terms+1)*(1-z*z))


# ln(10) = 3 ln(2) + ln(5/4), so every series argument is at most 1/3.
LN10 = tuple(3*x + y for x, y in zip(log_bounds(Q(2), 24), log_bounds(Q(5, 4), 24)))


def check_cell(r, period, jitter, pairs, times):
    left, right, pair, bp = (int(r[k]) for k in ('left', 'right', 'pair', 'bp'))
    assert 0 <= left < right <= period*SECOND and bp > 0
    i, j, upper = pairs[pair]
    bright = overlap_range(times[i], period, jitter, left, right)[0]
    dim = overlap_range(times[j], period, jitter, left, right)[1]
    assert bright > dim

    def log_ratio(n):
        baseline = 30*10000*SECOND
        return log_bounds(Q(baseline+n*bright, baseline+n*dim), 10)

    # Monotonicity in amplitude and independent worst-case exposure overlaps.
    limit = Q(2, 5)*upper
    assert log_ratio(bp)[0] >= limit*LN10[1], r
    # Rounding is checked for this witness only, not for a global optimum.
    assert log_ratio(bp-1)[1] < limit*LN10[0], r
    return bp


def main():
    times, pairs = inputs()
    need = set(product(PERIODS, (0, 1, 5)))
    covers = defaultdict(list)
    for r in read('integrated-cover'):
        covers[int(r['period']), int(r['jitter'])].append(r)
    cells = gaps = 0
    for row in read('integrated'):
        key = period, jitter = int(row['period']), int(row['jitter'])
        need.remove(key)
        rows = covers.pop(key, [])
        assert len(rows) == int(row['intervals'])
        if not rows:
            gap = int(row['gap_tick'])
            assert row['bp'] == '' and 0 <= gap < period*SECOND
            # At these phases both exposures of every listed pair stay dark.
            ids = {i for i, _, _ in pairs.values()}
            assert all(overlap_range(times[e], period, jitter, gap, gap) == (0, 0)
                       for e in ids), key
            gaps += 1
            continue
        assert row['gap_tick'] == ''
        end, maximum = 0, 0
        for r in sorted(rows, key=lambda a: int(a['left'])):
            assert int(r['left']) == end, (key, end)
            maximum = max(maximum, check_cell(r, period, jitter, pairs, times))
            end = int(r['right'])
            cells += 1
        assert end == period*SECOND and maximum == int(row['bp']), key
    assert not need and not covers and (cells, gaps) == (803, 3)
    print('OK: 632 pairs, 60 full phase covers,', cells,
          'exact integrated bounds,', gaps, 'uncovered phase witnesses.')


if __name__ == '__main__':
    main()
