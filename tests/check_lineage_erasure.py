"""Independent forward probabilities and exact integer resource tests."""

import csv
from fractions import Fraction as F
from itertools import product
from math import comb, factorial, fsum, isclose, log
from pathlib import Path

DATA = Path(__file__).resolve().parents[1] / "data"


def read(name):
    with (DATA / (name + ".csv")).open() as f:
        return list(csv.DictReader(f))


def close(a, b):
    assert isclose(float(a), float(b), rel_tol=2e-13, abs_tol=1e-27), (a, b)


def beta(a, b):
    """Integral of x^a (1-x)^b on [0,1]."""
    return F(1, (a+b+1) * comb(a+b, a))


def probability(trials, successes):
    a, b = successes, trials - successes
    return comb(trials, a) * (beta(a, b) / 2 + beta(a+1, b))


def forward(states, mass, b, mesh, upwards):
    """Round the number of children, then propagate the surviving mass.

    For a target interval [l,r], sum contributions from all M=bZ>=r
    using two running sums. Handle M in [l,r) at that interval only.
    """
    out = []
    idx = len(states) - 1
    intercept, slope = 0., 0.
    for j in range(len(mesh)-1, -1, -1):
        if upwards:
            left = mesh[j-1]+1 if j else 1
            right = mesh[j]
        else:
            left = mesh[j]
            right = mesh[j+1]-1 if j < len(mesh)-1 else left
        count = right - left + 1
        value = count * (intercept + slope * ((left+right) / 2))
        while idx >= 0 and b * states[idx] >= left:
            m = b * states[idx]
            width = min(right, m) - left + 1
            density = mass[idx] / ((m+1)*(m+2))
            value += width * density * ((m+4)/2 + left + (width-1)/2)
            intercept += density * ((m+4)/2)
            slope += density
            idx -= 1
        out.append(value)
    assert idx == -1
    return out[::-1]


def environment(rows, local):
    """No calls to the backward solver. Compare both endpoints at every n."""
    label = 'env_local_' if local else 'env_all_'
    states = [1]
    low = high = [1.]
    for n, row in enumerate(rows, 1):
        b = 2 if local and n > 1 else 4
        end = b * states[-1]
        # Grid blocks have constant stride while floor(k/512) is fixed.
        # Include the deterministic maxima independently of the striding.
        mesh = {4 * (2 if local else 4)**i for i in range(n)}
        first = 1
        while first <= end:
            stride = max(1, first//512)
            stop = min((stride+1)*512, end+1)
            block = range(first, stop, stride)
            mesh.update(block)
            first = block[-1] + stride
        mesh = sorted(mesh)
        low = forward(states, low, b, mesh, False)
        high = forward(states, high, b, mesh, True)
        states = mesh
        a, z = float(row[label+'lo']), float(row[label+'hi'])
        assert a <= z < a + .00004
        assert -3e-14 <= fsum(low) - a < 1.04e-12, (label, n, a, fsum(low))
        assert -3e-14 <= z - fsum(high) < 1.04e-12, (label, n, z, fsum(high))
        if end <= 512:
            assert abs(fsum(low) - fsum(high)) < 3e-15
            close(sum(k*p for k, p in zip(mesh, low)),
                  row['mean_local' if local else 'mean_all'])


def trees():
    rows = read("lineage-erasure")
    assert [int(r['n']) for r in rows] == list(range(1, 65))
    for m in range(1, 33):
        assert sum(probability(m,j) for j in range(m+1)) == 1
        for j in range(m+1):
            assert probability(m,j) == F(m+4+2*j, 2*(m+1)*(m+2))
    for n, row in enumerate(rows, 1):
        close(row['line'], F(7, 12)**n)
        for mode, b in (('local', 2), ('all', 4)):
            assert int(row['slots_'+mode]) == 4 * b**(n-1)
            close(row['mean_'+mode], 4 * b**(n-1) * F(7, 12)**n)
            extinct = 0.
            for _ in range(n-1):
                extinct = (5/12 + 7/12 * extinct)**b
            close(1 - (5/12 + 7/12 * extinct)**4, row['iid_'+mode])
    for local in (True, False):
        environment(rows, local)
    # E[log p] = -3/4. Check the critical thresholds and the analytic tail.
    assert log(2) < .75 < log(4)
    assert F(1, 2) * (F(1, 2) * 2 + F(2, 3)) == F(5, 6)
    eps = F(191, 10**7)
    e_lower = sum(F(1, factorial(i)) for i in range(7))
    assert F(27, 2) / e_lower * F(5, 6)**128 < eps**2
    assert F(rows[-1]['env_all_lo']) - eps > F('.736092')
    assert F(rows[-1]['env_all_hi']) < F('.736114')
    # Forward transmission fits. A return and one more transmission do not.
    assert 2*F(3, 16) < F(1, 2) < 3*F(3, 16)


def success(slots, shared):
    if shared:
        return 1 - beta(0, slots)/2 - beta(1, slots)
    return 1 - F(5, 12)**slots


def feasible(total, n, shared, delta):
    k, r = divmod(total, n)
    a, b = success(k, shared), success(k+1, shared)
    # Exact comparison without reducing the product of two huge fractions.
    return (delta.denominator * a.numerator**(n-r) * b.numerator**r >=
            delta.numerator * a.denominator**(n-r) * b.denominator**r)


def costs():
    rows = read('lineage-erasure-cost')
    nset = [*range(1,129), 150, 200, 250, 500, 1000, 2000, 5000, 10000]
    keys = [(row['target'], int(row['n'])) for row in rows]
    assert sorted(keys) == list(product(('0.75','0.95','0.99'), nset))
    for row in rows:
        n = int(row['n'])
        delta = 2*F(row['target']) - 1
        for name, shared in [('iid', False), ('env', True)]:
            budget = int(row[name])
            assert feasible(budget, n, shared, delta)
            assert not feasible(budget-1, n, shared, delta)
            close((1+float(success(4, shared))**n)/2, row[name+'4'])
    # Backwards choice of the purchase after any earlier success.
    for shared in (False, True):
        best = [F(1)] * 26
        for n in range(1, 7):
            best = [max(success(i, shared)*best[k-i] for i in range(k+1))
                    for k in range(26)]
            for k, value in enumerate(best):
                m, r = divmod(k, n)
                assert value == success(m, shared)**(n-r) * success(m+1, shared)**r


if __name__ == '__main__':
    trees()
    costs()
    print("64 depths, 256 forward bounds, 816 exact minima and both resource recursions OK")
