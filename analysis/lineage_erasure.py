"""Flagged one-quantum links. Bounds use integer rounding, not sampling."""

import csv
from math import exp, log, log1p
from pathlib import Path

DATA = Path(__file__).resolve().parents[1] / "data"
PASS = 7 / 12
DEPTH = 64
SCALE = 10**18
GRID = 512


def count_grid(b, depth):
    """Every integer near zero, then a multiplicative grid with exact end points."""
    end = 4 * b**(depth - 1)
    grid = {0}
    k = 1
    while k < end:
        grid.add(k)
        k += max(1, k // GRID)
    grid.update(4 * b**j for j in range(depth))
    return sorted(grid)


def transition(grid, lo, hi, b):
    """Backward survival probabilities for b outgoing links per parent.

    With M trials the mass of j survivors is (M+4+2j)/(2(M+1)(M+2)).
    Accumulate sums of f(j) and 2j*f(j) by monotone intervals. The common
    denominator is divided outwards only once per new state.
    """
    lower, upper = [0], [0]
    a_lo = a_hi = c_lo = c_hi = 0
    j = 1
    for parents in grid[1:]:
        size = b * parents
        if size > grid[len(lo)-1]:
            break
        while grid[j] <= size:
            left, right = grid[j-1], grid[j]
            count = right - left
            twice = count * (left + right + 1)
            # At the right endpoint the lower bound can use lo[j] itself.
            a_lo += (count - 1) * lo[j-1] + lo[j]
            c_lo += (twice - 2*right) * lo[j-1] + 2*right * lo[j]
            a_hi += count * hi[j]
            c_hi += twice * hi[j]
            j += 1
            if right == size:
                break
        tail = size - grid[j-1]
        tail_twice = tail * (size + grid[j-1] + 1)
        den = 2 * (size + 1) * (size + 2)
        low = (size + 4) * a_lo + c_lo
        high = (size + 4) * a_hi + c_hi
        if tail:
            scale = (size + 4) * tail + tail_twice
            low += scale * lo[j-1]
            high += scale * hi[j]
        lower.append(low // den)
        upper.append(-(-high // den))
    return lower, upper


def bounds(b, depth):
    """First generation has four links in both geometries."""
    grid = count_grid(b, depth)
    lo = hi = [0] + [SCALE] * (len(grid) - 1)
    for n in range(1, depth + 1):
        # M=4, k=1..4 are consecutive mesh points, mass at zero is irrelevant.
        low = sum((8 + 2*k) * lo[k] for k in range(1, 5)) // 60
        high = -(-sum((8 + 2*k) * hi[k] for k in range(1, 5)) // 60)
        yield low, high
        if n < depth:
            lo, hi = transition(grid, lo, hi, b)


def decimal(bound, upper):
    """Keep 12 decimals of the enclosure, rounded outwards."""
    k = -(-bound // 10**6) if upper else bound // 10**6
    return f"{k // 10**12}.{k % 10**12:012d}"


def tree():
    x, y = 1., 1.
    for n, (local, all_nodes) in enumerate(zip(bounds(2, DEPTH), bounds(4, DEPTH)), 1):
        y = 1 - (1 - PASS * y)**4
        yield dict(n=n, line=PASS**n, iid_local=1 - (1 - PASS * x)**4, iid_all=y,
                   env_local_lo=decimal(local[0], False), env_local_hi=decimal(local[1], True),
                   env_all_lo=decimal(all_nodes[0], False), env_all_hi=decimal(all_nodes[1], True),
                   mean_local=2*(2*PASS)**n, mean_all=(4*PASS)**n,
                   slots_local=2**(n+1), slots_all=4**n)
        x = 1 - (1 - PASS * x)**2


def log_survival(m, shared):
    loss = (m+4) / (2 * (m+1) * (m+2)) if shared else (5/12)**m
    return log1p(-loss)


def budget(n, target, shared):
    goal = log(2*target - 1)

    def enough(total):
        m, r = divmod(total, n)
        return (n-r) * log_survival(m, shared) + r * log_survival(m+1, shared) >= goal

    lo, hi = n-1, n
    while not enough(hi):
        hi *= 2
    while hi - lo > 1:
        mid = (hi + lo) // 2
        if enough(mid):
            hi = mid
        else:
            lo = mid
    return hi


def costs():
    for target in (.75, .95, .99):
        for n in (*range(1, 129), 150, 200, 250, 500, 1000, 2000, 5000, 10000):
            yield dict(n=n, target=target, iid=budget(n, target, False),
                       env=budget(n, target, True),
                       iid4=(1 + exp(n * log_survival(4, False))) / 2,
                       env4=(1 + exp(n * log_survival(4, True))) / 2)


if __name__ == "__main__":
    for name, calculate in (("lineage-erasure", tree), ("lineage-erasure-cost", costs)):
        rows = list(calculate())
        with (DATA / (name + ".csv")).open("w", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=rows[0], lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)
        print(name, len(rows))
