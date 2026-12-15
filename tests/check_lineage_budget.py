"""Standalone checks for the finite-energy sign relay. No analysis imports."""

import csv
from itertools import product
from math import erfc, exp, expm1, fsum, isclose, log, log1p, pi, prod, sqrt
from pathlib import Path
from statistics import NormalDist

DATA = Path(__file__).resolve().parents[1] / "data"
NS = list(range(1, 129)) + [150, 175, 200, 250, 300, 400, 500, 750, 1000,
                           1500, 2000, 3000, 5000, 7500, 10000, 20000,
                           50000, 100000, 250000, 500000, 1000000]
PROBS = (.75, .95, .99)


def read(name, depths):
    with (DATA / (name + ".csv")).open() as file:
        values = [{k: float(v) for k, v in row.items()} for row in csv.DictReader(file)]
    rows = {(a['target'], a['n']): a for a in values}
    assert set(rows) == set(product(PROBS, depths)) and len(rows) == len(values)
    return rows


def same(a, b):
    assert isclose(a, b, rel_tol=3e-12, abs_tol=3e-14), (a, b)


def log_corr(q):
    return log1p(-erfc(q / sqrt(2)))


def quantile(prob, n):
    lo, hi = 0., 12.
    while hi - lo > 3e-15:
        q = (lo + hi) / 2
        if n * log_corr(q) < log(2 * prob - 1):
            lo = q
        else:
            hi = q
    return (lo + hi) / 2


def price(q, gain):
    # Reconstruct the independently optimised input and kick.
    if q == 0:
        return 0.
    v = 1 / sqrt(1 + q*q)
    kick = q / (4 * sqrt(1 + gain**-2))
    t2 = q*q * (v + 1 / (4 * kick))
    return (t2 + (1-v)**2 / v) / 4 + kick + kick / gain**2


Q = quantile(.95, 1)


def slot_score(slots, n):
    if slots < n:
        return float('-inf')
    base, extra = divmod(slots, n)
    return ((n - extra) * log_corr(Q * sqrt(base))
            + extra * log_corr(Q * sqrt(1 + base)))


def indefinite(prob, rows):
    # Compute the entire sum from the difference of the remaining weights.
    # Independent forward tail check at every step, including the last 10^6.
    inv = NormalDist().inv_cdf
    previous = 0
    subtotal = 0.
    loss = -log(2 * prob - 1)
    for n in NS:
        def terms():
            before = log(2) / log(previous + 2)
            for i in range(previous + 1, n + 1):
                after = log(2) / log(i + 2)
                # Tiny probabilities need expm1 or an equivalent expansion.
                tail = -.5 * expm1(-loss * (before - after))
                q = -inv(tail)
                assert abs(log_corr(q) + loss * (before - after)) < 1e-13 * tail
                yield price(q, 2)
                before = after
        subtotal += fsum(terms())
        row = rows[prob, n]
        same(subtotal, row['open_total'])
        same(2 * row['open_success'] - 1, (2 * prob - 1)**(1 - log(2) / log(n + 2)))
        assert row['open_success'] > prob and subtotal > row['total']
        previous = n


def tables():
    rows = read("lineage-budget", NS)
    mixed = read("lineage-budget-mixed", [n for n in NS if n % 2 == 0])
    for prob in PROBS:
        threshold = log(2 * prob - 1)
        for n in NS:
            row = rows[prob, n]
            q = quantile(prob, n)
            assert row['I'] == 2
            same(q, row['q'])
            same(price(q, 2), row['per'])
            same(n * price(q, 2), row['total'])
            same(n * q / 2, row['floor_time'])
            same(row['flat'], (1 + .9**n) / 2)
            same(row['four'], (1 + exp(n * log_corr(2 * Q))) / 2)
            copies = int(row['copies'])
            assert row['copies'] == copies
            assert slot_score(copies - 1, n) < threshold - 1e-14
            assert slot_score(copies, n) >= threshold - 1e-14
            same(row['copy_cost'], copies * price(Q, 2))
            assert row['copy_cost'] >= row['total'] * (1 - 1e-13)
            if n % 2:
                continue
            m = mixed[prob, n]
            q1, q2 = m['q1'], m['q2']
            assert q1 < q < q2
            same(n * (log_corr(q1) + log_corr(q2)) / 2, threshold)
            # Equality of marginal return in log-correlation per unit energy.
            def slope(x, gain):
                derivative = sqrt(2 / pi) * exp(-x*x / 2 - log_corr(x))
                return 2 * derivative / (x / sqrt(1 + x*x) + sqrt(1 + gain**-2))
            same(slope(q1, 1), slope(q2, 2))
            same(m['per1'], price(q1, 1))
            same(m['per2'], price(q2, 2))
            same(m['total'], n * (price(q1, 1) + price(q2, 2)) / 2)
            same(m['uniform'], n * (price(q, 1) + price(q, 2)) / 2)
            assert row['total'] < m['total'] < m['uniform']
        indefinite(prob, rows)
    assert rows[.95, 105]['four'] > .95 > rows[.95, 106]['four']
    assert rows[.95, 100]['copies'] == 399
    return len(rows), len(mixed)


def direct():
    # Exhaust all small copy allocations, including uneven ones.
    for n in (2, 3, 4):
        best = {}
        for allocation in product(range(1, 7), repeat=n):
            value = sum(log_corr(sqrt(s) * Q) for s in allocation)
            total = sum(allocation)
            best[total] = max(value, best.get(total, float('-inf')))
        for total, value in best.items():
            same(value, slot_score(total, n))
    # TV after quantizing the full vector, by explicit sums over binary outputs.
    vectors = list(product((-1.2, -.6, .2, .7), repeat=2))
    law = {}
    for u in vectors:
        law[u] = [prod(.5 * erfc(-s*x/sqrt(2)) for x, s in zip(u, b))
                  for b in product((-1, 1), repeat=2)]
    for u, v in product(vectors, repeat=2):
        distance = sqrt(sum((x-y)**2 for x, y in zip(u, v)))
        tv = sum(abs(x-y) for x, y in zip(law[u], law[v])) / 2
        full = 1 - erfc(distance / sqrt(8))
        average = sum(price(abs(x), 2) for x in u + v) / 2
        assert tv <= full + 1e-15 and price(distance/2, 2) <= average + 1e-15
    # Delta/2 for travel, Delta/2 for measurement.
    assert 3 / 16 < 1 - 2**(-.5)
    assert log(2) / 2 < log(13/8)


if __name__ == "__main__":
    direct()
    fixed, mixed = tables()
    print(f"{fixed} budgets, {mixed} mixed durations, 3 indefinite schedules, "
          "256 binary channel pairs and exact small allocations OK")
