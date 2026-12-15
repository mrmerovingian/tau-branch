"""Independent integer audits of the dual partitions, GLS witnesses and sharpness."""
import csv
import sys
from fractions import Fraction as F
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "analysis"))
from echo_correlation import G, S, certificate


def read(name):
    with (ROOT / "data" / name).open(encoding="utf-8", newline="") as src:
        return list(csv.DictReader(src))


def input_data():
    rows = read("echo-six-flux.csv")
    assert len(rows) == 181
    assert sum(row["visit"] == "0" for row in rows) == 5
    result = {}
    for obj in set(row["id"] for row in rows):
        for mode in ("raw", "adc"):
            bands = [sorted((row for row in rows if row["id"] == obj
                             and row["band"] == b and int(row["visit"])),
                            key=lambda r: F(r["mjd"])) for b in ("W1", "W2")]
            n = len(bands[0])
            assert all([int(r["visit"]) for r in band] == list(range(1, n+1))
                       for band in bands)
            assert all(abs(F(x["mjd"])-F(y["mjd"])) < 2 for x, y in zip(*bands))
            result[obj, mode] = [[int(r[name].replace(".", "")) for r in band]
                                 for name in (mode, mode+"_err") for band in bands]
            assert all(len(r[name].split(".")[1]) == 4 for name in (mode, mode+"_err")
                       for band in bands for r in band)
    assert len(result) == 12 and sum(len(x[0]) for x in result.values()) == 176
    return result


def gls_by_minors(dat, b, rx, ry):
    # Carry the level and the fitted vector as two borders of the covariance.
    x, y, sx, sy = dat
    n = len(x)
    m, d = b.numerator, b.denominator
    scale = (rx.denominator*ry.denominator)**(n-1)
    dx = [int(scale*rx**k)*m*m for k in range(n)]
    dy = [int(scale*ry**k)*d*d for k in range(n)]
    z = [d*v-m*u for u, v in zip(x, y)]
    a = [[sx[i]*sx[j]*dx[abs(i-j)] + sy[i]*sy[j]*dy[abs(i-j)] for j in range(n)]
         + [1, z[i]] for i in range(n)] + [[1]*n+[0, 0], z+[0, 0]]
    # Bareiss elimination. The last two pivots are the two bordered determinants.
    prev = 1
    for i in range(n+1):
        p = a[i][i]
        assert p > 0 if i < n else p < 0
        for k in range(i+1, n+2):
            for j in range(i+1, n+2):
                a[k][j], rem = divmod(a[k][j]*p - a[k][i]*a[i][j], prev)
                assert rem == 0
        prev = p
    return F(-scale*a[-1][-1], prev)


def check_bound(v, l, h, bound):
    # Midpoint and derivative interval, exact common denominators throughout.
    co = [0]*len(v)
    for i, u in enumerate(v):
        for j, w in enumerate(v):
            co[abs(i-j)] += u*w
    if l == h == 0:
        assert co[0] <= bound
        return
    mid = (l+h)//2
    val, low, high, den = co[-1], 0, 0, 1
    for i in range(len(v)-1, 0, -1):
        z = (low*l, low*h, high*l, high*h)
        low = i*co[i]*den + min(z)
        high = i*co[i]*den + max(z)
        den *= G
        val = val*mid + co[i-1]*den
    assert val + max(-low, high)*(h-mid) <= bound*den


def cover(boxes, root):
    # Recover a full recursive bisection, excluding both overlaps and holes.
    if len(boxes) == 1:
        assert boxes[0] == root
        return
    for j in (0, 2, 4):
        cut = (root[j]+root[j+1])//2
        if not root[j] < cut < root[j+1]:
            continue
        left = [b for b in boxes if b[j+1] <= cut]
        right = [b for b in boxes if b[j] >= cut]
        if left and right and len(left)+len(right) == len(boxes):
            cover(left, root[:j+1]+(cut,)+root[j+2:])
            cover(right, root[:j]+(cut,)+root[j+1:])
            return
    raise AssertionError("partition has an uncovered cell or overlap")


def audit(dat, lo, count, rho):
    x, y, sx, sy = dat
    boxes = []
    for box, u, ux, uy in certificate(dat, lo, rho):
        assert sum(u) == 0 and len(u) == len(x)
        check_bound([a*b for a, b in zip(sx, u)], box[2], box[3], ux)
        check_bound([a*b for a, b in zip(sy, u)], box[4], box[5], uy)
        assert ux >= 0 and uy >= 0
        for t in box[:2]:
            m = sum(w*((G-t)*b-t*a) for a, b, w in zip(x, y, u))
            pen = t**2*ux + (G-t)**2*uy
            assert F(2*m, S*G) - F(pen, (S*G)**2) > lo
        boxes.append(box)
    assert len(boxes) == int(count)
    cover(boxes, (0, G) + ((-G, G)*2 if rho is None else (int(rho*G),)*4))


def sharp(dat, b, row):
    x, y, sx, sy = dat
    v = [p*p*b*b+q*q for p, q in zip(sx, sy)]
    z = [q-b*p for p, q in zip(x, y)]
    a = sum(e/w for e, w in zip(z, v))/sum(1/w for w in v)
    # Construct both extremal correlations implicitly from half-turn couplings.
    for stdev, key in [(sx, "share_x"), (sy, "share_y")]:
        weights = [(s*(e-a)/w)**2 for s, e, w in zip(stdev, z, v)]
        total = sum(weights)
        assert 0 < min(weights) and max(weights)/total <= F(row[key]) < F(1, 2)
        start = F(0)
        intervals = []
        for w in weights:
            intervals.append((start, start+w))
            start += w
        overlaps = [[sum(max(0, min(h, d+t)-max(l, c+t)) for t in (-total/2, total/2))
                     for c, d in intervals] for l, h in intervals]
        assert [sum(v) for v in overlaps] == weights
        assert all(v[i] == 0 for i, v in enumerate(overlaps))
        assert overlaps == [list(v) for v in zip(*overlaps)]


def tail(q, terms):
    # Independent bound via exp(-q/64)^32, alternating series.
    z = -F(q)/64
    assert -2 < z < 0
    s = F(1)
    for k in range(terms, 0, -1):
        s = 1+z*s/k
    poly = F(1)
    for k in range(6, 0, -1):
        poly = 1+F(q)*poly/(2*k)
    return 15052 * s**32 * poly


def main():
    dat = input_data()
    summary = read("echo-correlation.csv")
    curves = read("echo-correlation-ar.csv")
    assert len(summary) == 12 and set(dat) == {(r["id"], r["mode"]) for r in summary}
    cases = {"36047", "1666630"}
    assert len(curves) == 74 and {(r["id"], F(r["rho"])) for r in curves} == {
        (obj, F(j, 20)) for obj in cases for j in range(-18, 19)}
    cl, ch = F("51.572067922"), F("51.572067923")
    assert tail(cl, 39) > F(1, 20) > tail(ch, 40)
    for row in summary+curves:
        obj, mode, rho = row["id"], row.get("mode", "raw"), F(row.get("rho", "0"))
        values = dat[obj, mode]
        lo, hi, b = (F(row[k]) for k in ("q_lo", "q_hi", "slope"))
        assert hi-lo <= F(2, 10**6) and lo < gls_by_minors(values, b, rho, rho) < hi
        audit(values, lo, row["cells"], rho)
        if "rho" in row:
            continue
        n = int(row["n"])
        assert n == len(values[0])
        if mode != "raw" or obj not in cases:
            # For n=14 the chi²_12 tail is already above the 13-df test level.
            if n == 14:
                assert hi < 30 and F(15**5, 120*3**15)*15052 > F(1, 20)
            else:
                assert hi < cl
            assert not row["ar_lo"]
            continue
        assert n == 15
        assert 1 < F(row["lambda_lo"]) <= lo/ch < hi/cl <= F(row["lambda_hi"]) < 2
        assert 1+14*F(row["pair_safe"]) < lo/ch
        r = F(row["rho_safe"])
        assert (1+r)/(1-r) < lo/ch
        sharp(values, b, row)
        low, high, slope, rx, ry = [F(row[k]) for k in ("ar_lo", "ar_hi", "ar_b", "rho_x", "rho_y")]
        assert ch < low < gls_by_minors(values, slope, rx, ry) < high
        assert tail(low, 40) < F(row["p_all_ar"]) < F(".000242")
        audit(values, low, row["ar_cells"], None)
    print("OK: 88 pairs, 12 fits, 74 common AR(1) fits, 2 independent AR(1) cubes and spectral bounds")


if __name__ == "__main__":
    main()
