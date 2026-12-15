"""Independent simplex and sign-orbit checks. Run python3 -B tests/check_codeword.py."""
import csv
from collections import defaultdict
from math import atan, exp, expm1, fsum, isclose, log, log1p, pi, sqrt
from pathlib import Path
from random import Random

if __package__:
    from . import check_forecast as fc
    from . import check_holdout as ref
else:
    import check_forecast as fc
    import check_holdout as ref


DATA = Path(__file__).resolve().parents[1]/"data"
SLOTS = (1, 2, 4, 8, 3, 5, 6, 7, 9, 10, 11, 12, 13, 14, 15)
BITS = tuple(range(15))
PARTS = dict(data=BITS[:4], check=BITS[4:])
SECTORS = (46, 91)
LEVELS = [a/10000 for a in (0, 5, 10, 15, 20, 30, 40, 50, 75, 100, 150, 200, 300, 500)]
SCALE = 10**12
CODES = []
for x in range(16):
    signs = [1-2*((x >> j) % 2) for j in range(4)]
    polar = {1 << j: signs[j] for j in range(4)}
    for j in SLOTS[4:]:
        start = j & -j
        polar[j] = polar[start]*polar[j-start]
    CODES.append(tuple(polar[k] for k in SLOTS))
assert all(sum(a != b for a, b in zip(w, v)) == 8 for w in CODES for v in CODES if w != v)


def table(name, keys):
    with (DATA / f"codeword{name}.csv").open() as f:
        rows = list(csv.DictReader(f))
    out = {tuple(r[k] if k in ("model", "mode", "part") else float(r[k]) for k in keys): r for r in rows}
    assert len(rows) == len(out)
    return out


def check(x, y):
    assert isclose(float(x), float(y), abs_tol=1e-12, rel_tol=2e-8), (x, y)


def geometry(sector, data, layout):
    duration = 600 if sector == 46 else 200
    slots = defaultdict(lambda: [[], []])
    for clock, flux in data:
        t = clock["hjd"]-1565*86400-73650
        k, dt = divmod(t, 5760)
        u = dt-2880
        if duration/2 <= abs(u) <= 2880-duration/2:
            slots[int(k)][int(u > 0)].append((u, clock["hjd"], flux))
    cells = defaultdict(lambda: [[] for _ in BITS])
    for k, groups in slots.items():
        if min(map(len, groups)) < 2:
            continue
        # Pool slopes calculated from the deviations within each half.
        centers = [sum(u for u, _, _ in g)/len(g) for g in groups]
        var = fsum((u-m)**2 for g, m in zip(groups, centers) for u, _, _ in g)
        c = (centers[0]-centers[1])/var
        weights = [(u, t, f, sign/len(g)-c*(u-m))
                   for g, m, sign in zip(groups, centers, (1, -1)) for u, t, f in g]
        check(fsum(w for u, t, f, w in weights if u < 0), 1)
        check(fsum(w for u, t, f, w in weights if u > 0), -1)
        assert abs(fsum(w*u for u, t, f, w in weights)) < 1e-8
        cells[k//30][k % 15].append(weights)
    parts = [k for k in sorted(cells) if all(cells[k])]
    assert len(parts) == (7 if sector == 46 else 8)
    weights, scores = [], {j: [] for j in ref.SOURCES}
    for key in parts:
        grid = []
        block = {j: [] for j in ref.SOURCES}
        for i, slot in enumerate(cells[key]):
            frames = [(u, t, flux, v/len(slot)) for day in slot for u, t, flux, v in day]
            r = layout.pop((sector, key, i+1))
            assert len(frames) == int(r["frames"])
            check(fsum(abs(w)*(u/86400)**2/2 for u, t, f, w in frames), r["moment2"])
            grid.append([(t, v) for _, t, _, v in frames])
            for j in ref.SOURCES:
                # Relative log-flux, evaluated from pairwise ratios.
                block[j].append(fsum(w*log(flux[j]/flux[b])/5
                                     for _, _, flux, w in frames for b in ref.SOURCES if b != j))
        weights.append(grid)
        for j in block:
            scores[j].append(block[j])
    return weights, scores


def student(t, nu):
    # Direct antiderivative in x=t/sqrt(nu+t²). nu=6 polynomial, nu=7
    # reduces by x=sin(theta) to the elementary integral of cos(theta)^6.
    assert nu in (6, 7)
    x = t/sqrt(nu+t*t)
    if nu == 6:
        return .5-15/16*(x-2*x**3/3+x**5/5)
    z = x*sqrt(1-x*x)
    area = (z*(1-x*x)**2 + 5*(z*(1-x*x)+3*(z+atan(t/sqrt(7)))/2)/4)/6
    return .5-area*16/(5*pi)


def quantile(nu, tests):
    a, b = 0., 20.
    for _ in range(52):
        x = (a+b)/2
        if student(x, nu)*tests > .05:
            a = x
        else:
            b = x
    return (a+b)/2


def guard(row, weights, signs, part):
    n = len(weights)
    assert n == int(row["blocks"])
    rows = [sorted((t, w*signs[i]/len(part)) for i in part for t, w in grid[i]) for grid in weights]
    tests = []
    for name, h in (("white", 0), ("ou", 1), ("ou", 24), ("ou", 96), ("smooth", 24), ("smooth", 96)):
        V = fc.covariance(rows, name, h)
        root = fc.factor(V)
        det = 2*sum(log(v[-1]) for v in root)
        val = sum(map(sum, V))/n
        tests.append((exp((det-n*log(val))/(2*(n-1))), name, h))
    g, name, h = min(tests)
    assert row["kind"] == name and h == int(row["hours"])
    check(row["g"], g)
    check(student(float(row["critical"])*g, n-1)*96, .05)
    return g, quantile(n-1, 96)/g


def mean(items):
    items = list(items)
    return fsum(items)/len(items)


def panel(grid, m, indices):
    z = [mean(row[i]*CODES[m][i] for i in indices) for row in grid]
    y = mean(z)
    return y, sqrt(mean((v-y)**2 for v in z)/(len(grid)-1))


def compare_values(series, guards, limits):
    scores = table("-scores", ("idx", "sector", "word", "part"))
    words = table("", ("idx", "word"))
    bits = table("-bits", ("idx", "sector", "bit"))
    cases = table("-limit", ("word", "rho"))
    for idx in ref.SOURCES:
        observed = {}
        for s in SECTORS:
            observed[s] = [mean(col) for col in zip(*series[s][idx])]
            for j, v in enumerate(observed[s]):
                r = bits.pop((idx, s, j+1))
                check(v, r["estimate"])
                assert int(r["mask"]) == SLOTS[j]
        for m, sign in enumerate(CODES):
            row = words.pop((idx, m))
            assert row["bits"] == "".join(str(int(c < 0)) for c in sign)
            margin, ratio = 10., 10.
            bounds = defaultdict(list)
            for s in SECTORS:
                e = [v*c for v, c in zip(observed[s], sign)]
                assert sum(v < 0 for v in e) == int(row[f"errors{s}"])
                margin = min(margin, *e)
                for label, indices in PARTS.items():
                    v, d = panel(series[s][idx], m, indices)
                    r = scores.pop((idx, s, m, label))
                    cc = limits[s, m, label]
                    ratio = min(ratio, v/(cc*d))
                    for k, value in (("b", v), ("se", d), ("t", v/d), ("critical", cc)):
                        check(value, r[k])
                    if idx == 0:
                        for rho in (0, 1, 3):
                            h = quantile(len(series[s][idx])-1, 4)*sqrt(1+rho)/guards[s, m, label]
                            bounds[rho].append((v+h*d, s, label))
            check(margin, row["margin"])
            check(ratio, row["ratio"])
            assert margin < 0 and row["decoded"] == row["accepted"] == "0"
            assert row["hits"] == row["total"] == "32768"
            for rho, cuts in bounds.items():
                b, s, label = min(cuts)
                r = cases.pop((m, rho))
                assert int(r["sector"]) == s and r["part"] == label
                check(b, r["beta"])
                check(expm1(max(0, b)), r["upper"])
    assert not any([scores, words, bits, cases])


def phase_selection(real, guards):
    data = table("-selection", ("mode", "word"))
    for m in range(16):
        for mode in ("gauss91", "scan288", "sign91"):
            row = data.pop((mode, m))
            beta = float(row["beta"])
            check(row["upper"], expm1(max(0., beta)))
            if mode == "sign91":
                # Invert the complete lower-tail rank directly on both
                # sides of the reported boundary, without sorting means.
                for offset in (-1.e-11, 1.e-11):
                    p = []
                    for part in PARTS.values():
                        v = [mean(grid[i]*CODES[m][i] for i in part)-beta-offset for grid in real[91]]
                        orbit = [0.]
                        for a in v:
                            orbit = [x+d for x in orbit for d in (a, -a)]
                        # Tie with the all-positive assignment is mandatory.
                        p.append(sum(x <= orbit[0] for x in orbit)/len(orbit))
                    assert (min(p) <= .025) == (offset > 0), (m, beta, offset, p)
            else:
                cuts = []
                for s in (SECTORS if mode == "scan288" else (91,)):
                    n = len(real[s])
                    q = quantile(n-1, 1152 if mode == "scan288" else 2)
                    for key, part in PARTS.items():
                        b, se = panel(real[s], m, part)
                        cuts.append(b+se*q/guards[s, m, key])
                check(min(cuts), beta)
    assert not data


def simulated(weights, values, model, scales):
    # Direct summation of exp(-dt/24h), no temporal recursion.
    rng = Random(340273)
    root, scale = {}, {}
    for s in SECTORS:
        all_cells = [row for grid in weights[s] for row in grid]
        v = [[0.]*len(all_cells) for _ in all_cells]
        for i, p in enumerate(all_cells):
            if model == "white":
                v[i][i] = sum(b*b for _, b in p)
            else:
                for j in range(i+1):
                    v[i][j] = v[j][i] = fsum(
                        a*b*exp(-abs(t-u)/86400)
                        for t, a in p for u, b in all_cells[j])
        root[s] = fc.factor(v)
        # Match the sum of pairwise squared differences at fixed slot.
        den = num = 0.
        for j in range(len(weights[s])):
            for k in range(j):
                for i in BITS:
                    q, p = j*15+i, k*15+i
                    den += v[p][p]+v[q][q]-2*v[q][p]
                    num += (values[s][j][i]-values[s][k][i])**2
        scale[s] = sqrt(num/den)
        check(scale[s], scales[f"scale{s}"])
    for rep in range(2048):
        x = {}
        for s, c in root.items():
            g = [rng.gauss(0., 1.) for _ in c]
            v = [scale[s]*sum(u*y for u, y in zip(row, g)) for row in c]
            x[s] = [v[i:i+15] for i in range(0, len(v), 15)]
        yield x, rep % 16


def cutoffs(x, m):
    """Solve the sign-mask inequalities for every injection at once.

    Multiply by the true word first. The candidate set is preserved because
    the code is linear. With increasing dose each inequality only tightens.
    """
    data = {s: [[round(v*SCALE)*e for e, v in zip(CODES[m], row)] for row in grid]
            for s, grid in x.items()}
    n = 56  # common denominator of the two sector means
    margin = min(sum(col)*(n//len(grid)) for grid in data.values() for col in zip(*grid))
    start = max(0, (-margin)//n+1)
    survive = {}
    for s, grid in data.items():
        w = n//len(grid)
        limits = defaultdict(list)
        # Enumerate in Gray-code order by toggling one row at a time.
        y = [sum(col)*w for col in zip(*grid)]
        shift, previous = n, 0
        for i in range(1 << len(grid)):
            if i:
                gray = i ^ (i >> 1)
                j = (previous ^ gray).bit_length()-1
                u = -2*w if gray > previous else 2*w
                y = [v+u*r for v, r in zip(y, grid[j])]
                shift += u
                previous = gray
            t = start*shift
            threshold = start*n+margin
            if abs(y[0]+t) < threshold:
                continue
            candidate = sum(1 << j for j in range(4) if y[j]+t < 0)
            bound = 10**20
            for j, sign in enumerate(CODES[candidate]):
                rhs = sign*y[j]-margin
                coeff = n-sign*shift
                if rhs < start*coeff:
                    break
                if coeff:
                    bound = min(bound, rhs//coeff)
            else:
                limits[candidate].append(bound)
        survive[s] = limits
    return start, {j: (v, survive[91][j]) for j, v in survive[46].items() if j in survive[91]}


def power(weights, values, limits):
    rows = table("-power", ("model", "alpha"))
    details = table("-injections", ("word", "alpha"))
    for model in ("observed", "white", "ou24"):
        observed = model == "observed"
        sample = rows[model, 0]
        iterator = ((values, m) for m in range(16)) if observed else simulated(
            weights, values, model, sample)
        counts = {a: [0]*4 for a in LEVELS}
        for case, (x, m) in enumerate(iterator):
            # All observed/simulated zero-dose runs fail at the sign level.
            hard = [tuple(1 if sum(col) > 0 else -1 for col in zip(*x[s])) for s in SECTORS]
            assert hard[0] != hard[1] or hard[0] not in CODES
            start, pairs = cutoffs(x, m)
            threshold = -1.
            for s in SECTORS:
                for label, idx in PARTS.items():
                    b, se = panel(x[s], m, idx)
                    threshold = max(threshold, limits[s, m, label]*se-b)
            for a in LEVELS:
                if not a and case and observed:
                    continue
                dose = round(SCALE*log1p(a))
                decoded = dose >= start
                hits = 32768
                if decoded:
                    hits = sum(sum(c >= dose for c in p)*sum(c >= dose for c in q)
                               for p, q in pairs.values())
                    assert hits >= 1
                exact = hits <= 273  # floor(32768*0.05/6)
                accepted = exact and log1p(a) > threshold
                stats = (1, decoded, exact, accepted)
                for k, add in enumerate(stats):
                    counts[a][k] += add
                if observed:
                    row = details.pop((m if a else -1, a))
                    assert int(row["hits"]) == hits and int(row["total"]) == 32768
                    assert tuple(int(row[k]) for k in ("decoded", "exact", "accepted")) == stats[1:]
        for a, values_ in counts.items():
            r = rows.pop((model, a))
            assert [int(r[k]) for k in ("trials", "decoded", "exact", "accepted")] == values_, (r, values_)
            assert (r["scale46"], r["scale91"]) == (sample["scale46"], sample["scale91"])
    assert not rows and not details


def main():
    data = ref.frames()
    layout = table("-layout", ("sector", "block", "bit"))
    tests = table("-thresholds", ("sector", "word", "part"))
    weights, vals, guards, limits = {}, {}, {}, {}
    for s in SECTORS:
        weights[s], vals[s] = geometry(s, data[s], layout)
        for m, word in enumerate(CODES):
            for label, part in PARTS.items():
                key = s, m, label
                guards[key], limits[key] = guard(tests.pop(key), weights[s], word, part)
    assert not tests and not layout
    compare_values(vals, guards, limits)
    real = {s: vals[s][0] for s in SECTORS}
    phase_selection(real, guards)
    power(weights, real, limits)
    print("Codeword OK: 225 slots, 96 candidate comparisons, 64 noise guards, "
          "96 limits, 209 unmodified or injected trials and 2 x 2048 noise draws.")


if __name__ == "__main__":
    main()
