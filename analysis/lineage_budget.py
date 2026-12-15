"""Energy and integer copy counts for a chain of Gaussian sign measurements."""

import csv
from math import ceil, erfc, exp, expm1, hypot, log, log1p, sqrt
from pathlib import Path
from statistics import NormalDist

DATA = Path(__file__).resolve().parents[1] / "data"
DEPTHS = tuple(range(1, 129)) + (
    150, 175, 200, 250, 300, 400, 500, 750, 1000, 1500, 2000, 3000, 5000,
    7500, 10_000, 20_000, 50_000, 100_000, 250_000, 500_000, 1_000_000,
)
TARGETS = (.75, .95, .99)
NORMAL = NormalDist()
Q0 = -NORMAL.inv_cdf(.05)


def quantile(loss):
    """Return q with -log(2 Phi(q) - 1) = loss, using the small tail."""
    return -NORMAL.inv_cdf(-.5 * expm1(-loss))


def cost(q, gain):
    return .5 * (hypot(1, q) - 1 + hypot(1, 1 / gain) * q)


def slot_loss(count):
    # One step combines all raw, independent readouts before deciding the sign.
    if count == 1:
        return -log(.9)
    return -log1p(-erfc(Q0 * sqrt(count / 2)))


def min_copies(n, loss, q):
    """The best precommitted integer allocation uses adjacent counts."""
    lo, hi = n - 1, n * max(1, ceil((q / Q0)**2) + 1)
    while hi > lo + 1:
        total = (hi + lo) // 2
        per, extra = divmod(total, n)
        current = (n - extra) * slot_loss(per) + extra * slot_loss(per + 1)
        if current <= loss:
            hi = total
        else:
            lo = total
    return hi


def indefinite(loss, depths):
    """A single schedule with sum of the weights equal to one."""
    j = 0
    total = 0.
    correction = 0.
    for n in depths:
        while j < n:
            j += 1
            weight = log(2) * log1p(1 / (j + 1)) / (log(j + 1) * log(j + 2))
            # Compensated summation for the accumulated ledger.
            increment = cost(quantile(loss * weight), 2) - correction
            updated = total + increment
            correction = (updated - total) - increment
            total = updated
        achieved = .5 * (1 + exp(-loss * (1 - log(2) / log(n + 2))))
        yield n, total, achieved


def homogeneous():
    for target in TARGETS:
        loss = -log(2 * target - 1)
        for n, open_total, open_success in indefinite(loss, DEPTHS):
            q = quantile(loss / n)
            per = cost(q, 2)
            copies = min_copies(n, loss, q)
            yield dict(n=n, target=target, I=2, q=q, per=per, total=n * per,
                       flat=(1 + exp(-n * slot_loss(1))) / 2,
                       four=(1 + exp(-n * slot_loss(4))) / 2,
                       copies=copies, copy_cost=copies * cost(Q0, 2),
                       open_total=open_total, open_success=open_success, floor_time=n * q / 2)


def marginal(loss, gain):
    # -dC/dloss, up to a common positive factor.
    q = quantile(loss)
    return (hypot(1, 1 / gain) + q / hypot(1, q)) * exp(q * q / 2 - loss)


def mixed():
    for target in TARGETS:
        for n in DEPTHS:
            if n % 2:
                continue
            pair_loss = -2 * log(2 * target - 1) / n
            lo, hi = 0., pair_loss
            for _ in range(60):
                mid = (lo + hi) / 2
                if marginal(mid, 1) > marginal(pair_loss - mid, 2):
                    lo = mid
                else:
                    hi = mid
            loss1 = (lo + hi) / 2
            q1, q2 = quantile(loss1), quantile(pair_loss - loss1)
            q = quantile(pair_loss / 2)
            total = n * (cost(q1, 1) + cost(q2, 2)) / 2
            uniform = n * (cost(q, 1) + cost(q, 2)) / 2
            yield dict(n=n, target=target, q1=q1, q2=q2,
                       per1=cost(q1, 1), per2=cost(q2, 2), total=total, uniform=uniform)


if __name__ == "__main__":
    for name, calculate in (("lineage-budget", homogeneous), ("lineage-budget-mixed", mixed)):
        rows = list(calculate())
        with (DATA / (name + ".csv")).open("w", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=rows[0], lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)
        print(name, len(rows))
