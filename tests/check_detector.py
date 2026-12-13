"""Check the conditional readout model, both signs, and the archived results."""
import csv
import math
import random
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "analysis"))
import detector as d


def archive(name, expected):
    with (d.DATA / (name + ".csv")).open(encoding="utf8") as f:
        rows = list(csv.DictReader(f))
    assert len(rows) == len(expected)
    for row, values in zip(rows, expected):
        assert row.keys() == values.keys()
        for key, x in values.items():
            if isinstance(x, str):
                assert row[key] == x
            else:
                assert math.isclose(float(row[key]), x, rel_tol=1e-11)


def density_tv(mu, sigma):
    # Direct integral of |p1-p0|/2 over both tails, independent of erf.
    def density(x):
        return math.exp(-.5 * (x / sigma)**2) / (math.sqrt(2 * math.pi) * sigma)

    h = (abs(mu) + 10 * sigma) / 40000
    return h * math.fsum(abs(density(i*h - mu) - density(i*h + mu))
                         for i in range(1, 40001))


def simulate(mu, count=100000):
    # Generate the raw voltages, including independent offset calibration.
    rng = random.Random(90402)
    gain, offset = 2.5, 1e-4
    errors = 0
    for j in range(count):
        sign = 1 if j % 2 else -1
        signal = sign * mu * d.ALPHA / 4
        raw = offset + gain * (signal + rng.gauss(0, d.NOISE))
        dark = sum(offset + gain * rng.gauss(0, d.NOISE)
                   for _ in range(d.DARK_COUNT)) / d.DARK_COUNT
        errors += sign * (raw - dark) < 0
    return errors / count


def check():
    assert d.decision(0, 0) == (.5, 0., .5)
    assert d.decision(-1, 0) == (0., 1., 1.)
    assert d.decision(1, 0) == (0., 1., 0.)
    assert d.decision(-1)[2] > .5 > d.decision(1)[2]
    # An internal minimum at a non-endpoint offset, and a clipped clock.
    t, y = [-2., 0., 2.], [2., 0., 2.]
    assert math.isclose(d.mean_floor(t, y, .13, .2, 1.), .25)
    assert math.isclose(d.exposure(t, y, 0., 2.), .5)
    try:
        d.exposure(t, y, 2.)
    except ValueError:
        pass
    else:
        raise AssertionError("out-of-range exposure")
    cases, checks = d.calculate()
    archive("detector", cases)
    archive("detector-controls", checks)
    assert [sum(r["family"] == f for r in cases) for f in d.SERIES] == [11, 9]
    assert [sum(r["control"] == c for r in checks) for c in ("test_field", "mesh")] == [5, 6]
    for r in cases:
        assert .95 < r["mean_floor"] <= r["mean"] < r["peak"]
        assert .014 < r["p"] <= r["p_worst"] < .01617
        assert r["p_fixed"] <= r["p_fixed_sign"]
        for suffix in ("", "_fixed", "_square"):
            assert math.isclose(r["tv" + suffix] + 2 * r["p" + suffix], 1.)
        assert r["p_square"] == .5
    for row in checks:
        if row["control"] == "test_field":
            assert abs(row["dt"]) < 4e-10 and abs(row["dy"]) < 3e-9
        else:
            assert 1e-4 < abs(row["dt"]) < 3e-4 and 5e-6 < abs(row["dy"]) < 5e-5
    base = next(r for r in cases if r["dose"] == 0)
    late = max(cases, key=lambda r: r["arrival"])
    assert base["mean"] == base["mean_fixed"]
    assert late["k"] == 4 and late["energy"] == .001
    assert .6657 < late["delay"] < .6658 and late["tv_fixed"] < 1e-9
    for r in (base, late):
        assert abs(density_tv(r["mean"], r["sigma"]) - r["tv"]) < 2e-8
    observed = simulate(base["mean"])
    assert abs(observed - base["p"]) < 5 * math.sqrt(base["p"]*(1-base["p"])/100000)
    print(f"Проверены 20 пар и 11 контролей. Для фона p = {base['p']:.7f}, "
          f"частота ошибок в 100 000 испытаний {observed:.5f}.")


if __name__ == "__main__":
    check()
