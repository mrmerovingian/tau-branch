"""Bonferroni colour tests under correlated W1/W2 visits. Standard library only."""
import csv
from fractions import Fraction as F
from math import sqrt
from pathlib import Path

DATA = Path(__file__).resolve().parents[1] / "data"
G = 100 * 2**40   # parameter grid for exact dyadic subdivision and steps of 1/20
S = 10**12         # integer denominator of the dual vector
# Trial bounds, b, rho_x, rho_y. A local search is not used as a lower bound.
TRIAL = {
    "36047": ("65.58", "65.582", ".80757", ".23326", ".20596"),
    "1666630": ("64.88", "64.885", "1.35195", "-.31390", ".58567"),
}
CRIT14 = (F("51.572067922"), F("51.572067923"))
FAMILY = 15052


def read(name):
    with (DATA / name).open(encoding="utf-8", newline="") as source:
        return list(csv.DictReader(source))


def series():
    rows = read("echo-six-flux.csv")
    for obj in dict.fromkeys(r["id"] for r in rows):
        pairs = {}
        for row in rows:
            if row["id"] == obj and row["visit"] != "0":
                key = row["band"], int(row["visit"])
                assert key not in pairs
                pairs[key] = row
        n = len(pairs) // 2
        assert n in (14, 15) and len(pairs) == 2*n
        for mode in ("raw", "adc"):
            vectors = []
            for field in (mode, mode + "_err"):
                for band in ("W1", "W2"):
                    values = [10000 * F(pairs[band, i][field]) for i in range(1, n+1)]
                    assert all(v.denominator == 1 for v in values)
                    vectors.append(list(map(int, values)))
            yield (obj, mode), vectors


def gls(dat, b, rx, ry):
    """Eliminate the intercept by differencing against the final paired visit.

    Fractions give exact upper bounds. Floats only guide the dual search.
    """
    x, y, sx, sy = dat
    n = len(x)
    px, py = [rx**k for k in range(n)], [ry**k for k in range(n)]
    d = [yi-b*xi for yi, xi in zip(y, x)]
    cov = [[b*b*sx[i]*sx[j]*px[abs(i-j)] + sy[i]*sy[j]*py[abs(i-j)]
            for j in range(n)] for i in range(n)]
    rows = [[cov[i][j]-cov[i][-1]-cov[-1][j]+cov[-1][-1] for j in range(n-1)]
            + [d[i]-d[-1]] for i in range(n-1)]
    for i, row in enumerate(rows):
        assert row[i] > 0
        for other in rows[i+1:]:
            multiplier = other[i] / row[i]
            for k in range(i+1, n):
                other[k] -= multiplier * row[k]
    w = [0]*(n-1)
    for i in range(n-2, -1, -1):
        w[i] = (rows[i][-1] - sum(rows[i][j]*w[j] for j in range(i+1, n-1))) / rows[i][i]
    w.append(-sum(w))
    return sum(wi*di for wi, di in zip(w, d)), w


def candidate(dat, rho):
    """An upper-bound witness only. The separate subdivision proves globality."""
    l, h = 0., 1.
    ratio = (sqrt(5)-1)/2
    r = float(rho)

    def value(t):
        return gls(dat, t/(1-t), r, r)[0]

    a, b = 1-ratio, ratio
    qa, qb = value(a), value(b)
    for _ in range(40):
        if qa < qb:
            h, b, qb = b, a, qa
            a = h-ratio*(h-l)
            qa = value(a)
        else:
            l, a, qa = a, b, qb
            b = l+ratio*(h-l)
            qb = value(b)
    t = a if qa < qb else b
    return F(f"{t/(1-t):.9f}")


def coefficients(v):
    # v^T R(rho) v = sum c_k rho^k.
    return [(2 if k else 1)*sum(a*b for a, b in zip(v, v[k:])) for k in range(len(v))]


def upper(c, l, h):
    """Enclose a polynomial on [l/G,h/G] by its midpoint and interval derivative."""
    if l == h == 0:
        return c[0]
    mid = (l+h)//2
    vl = vh = dl = dh = 0
    for k in range(len(c)-1, 0, -1):
        p = (dl*l, dl*h, dh*l, dh*h)
        dl, dh = k*c[k]+min(p)//G, k*c[k]-(-max(p)//G)
        vl, vh = c[k]+min(vl*mid, vh*mid)//G, c[k]-(-max(vl*mid, vh*mid)//G)
    return c[0] + (max(mid*vl, mid*vh) + max(-dl, dh)*(h-mid) + G-1)//G


def certificate(dat, target, rho=None):
    """Yield a partition with exact simultaneous lower bounds for every slope.

    rho=None covers the full cube, including limits at singular covariance.
    For specified common rho only t varies. Each leaf carries an integer witness.
    """
    x, y, sx, sy = dat
    if rho is None:
        pending = [(0, G, -G, G, -G, G)]
    else:
        fixed = F(rho)*G
        assert fixed.denominator == 1
        pending = [(0, G) + (int(fixed),)*4]
    rhs = target.numerator * (S*G)**2
    while pending:
        box = pending.pop()
        tl, th, xl, xh, yl, yh = box
        t, rx, ry = [(a+b)//2 for a, b in zip(box[::2], box[1::2])]
        # Keep the trial linear system well conditioned near |rho|=1.
        # Only the witness, never the region to be proved, is clipped.
        _, w = gls(dat, t/(G-t), max(-.9, min(.9, rx/G)), max(-.9, min(.9, ry/G)))
        u = [round(wi*S*G/(G-t)) for wi in w[:-1]]
        u.append(-sum(u))
        cx = coefficients([ui*si for ui, si in zip(u, sx)])
        cy = coefficients([ui*si for ui, si in zip(u, sy)])
        ux, uy = upper(cx, xl, xh), upper(cy, yl, yh)
        dx = sum(ui*xi for ui, xi in zip(u, x))
        dy = sum(ui*yi for ui, yi in zip(u, y))

        def lower(z, vx, vy):
            return 2*S*G*((G-z)*dy-z*dx) - z*z*vx - (G-z)**2*vy

        if min(lower(tl, ux, uy), lower(th, ux, uy))*target.denominator > rhs:
            yield box, u, ux, uy
            continue
        mx, my = upper(cx, rx, rx), upper(cy, ry, ry)
        losses = (lower(t, mx, my)-min(lower(tl, mx, my), lower(th, mx, my)),
                  t*t*(ux-mx), (G-t)**2*(uy-my))
        j = 2*max(range(3), key=losses.__getitem__)
        mid = (box[j]+box[j+1])//2
        if not box[j] < mid < box[j+1]:
            raise ArithmeticError(f"unresolved cell at {box} for {target}")
        pending.append(box[:j+1]+(mid,)+box[j+2:])
        pending.append(box[:j]+(mid,)+box[j+1:])


def bracket(dat, rho):
    slope = candidate(dat, rho)
    q, _ = gls(dat, slope, rho, rho)
    unit = F(1, 10**6)
    hi = (q//unit+1)*unit
    lo = hi-2*unit
    assert lo < q < hi
    count = sum(1 for _ in certificate(dat, lo, rho))
    return lo, hi, slope, count


def tail14(q, terms=112):
    """Rational bracket on P(chi²_14 >= q), reciprocal Taylor series for exp(q/2)."""
    z = F(q)/2
    assert z < terms+2
    term = partial = numerator = F(1)
    for k in range(1, terms+1):
        term *= z/k
        partial += term
        if k <= 6:
            numerator += term
    remainder = (term*z/(terms+1))/(1-z/(terms+2))
    return numerator/(partial+remainder), numerator/partial


def largest_shares(dat, b):
    x, y, sx, sy = dat
    var = [b*b*p*p+q*q for p, q in zip(sx, sy)]
    raw = [yy-b*xx for xx, yy in zip(x, y)]
    a = sum(e/v for e, v in zip(raw, var))/sum(1/v for v in var)
    for scale in (sx, sy):
        weights = [(s*(e-a)/v)**2 for s, e, v in zip(scale, raw, var)]
        assert min(weights) > 0
        yield max(weights)/sum(weights)


def decimal(value, digits, up=False):
    den = 10**digits
    n = -((-value*den)//1) if up else (value*den)//1
    return f"{n//den}.{n%den:0{digits}d}"


def generate():
    assert tail14(CRIT14[0])[0]*FAMILY > F(1, 20) > tail14(CRIT14[1])[1]*FAMILY
    summary, curves = [], []
    for (obj, mode), dat in series():
        lo, hi, b, count = bracket(dat, F(0))
        row = dict(id=obj, mode=mode, n=len(dat[0]), q_lo=decimal(lo, 6),
                   q_hi=decimal(hi, 6), slope=decimal(b, 9), cells=count)
        if mode == "raw" and obj in TRIAL:
            shares = list(largest_shares(dat, b))
            assert max(shares) < F(1, 2)
            low, high = lo/CRIT14[1], hi/CRIT14[0]
            assert 1 < low < high < 2
            ar_lo, ar_hi, slope, rx, ry = map(F, TRIAL[obj])
            assert gls(dat, slope, rx, ry)[0] < ar_hi
            cells = sum(1 for _ in certificate(dat, ar_lo))
            row.update(lambda_lo=decimal(low, 8), lambda_hi=decimal(high, 8, True),
                       pair_safe=decimal((low-1)/(len(dat[0])-1), 8),
                       rho_safe=decimal((low-1)/(low+1), 8),
                       share_x=decimal(shares[0], 7, True), share_y=decimal(shares[1], 7, True),
                       ar_lo=decimal(ar_lo, 2), ar_hi=decimal(ar_hi, 3), ar_cells=cells,
                       ar_b=decimal(slope, 5), rho_x=f"{float(rx):.5f}", rho_y=f"{float(ry):.5f}",
                       p_all_ar=decimal(FAMILY*tail14(ar_lo)[1], 10, True))
            for j in range(-18, 19):
                rho = F(j, 20)
                l, h, s, count = bracket(dat, rho)
                curves.append(dict(id=obj, rho=f"{float(rho):.2f}", q_lo=decimal(l, 6),
                                   q_hi=decimal(h, 6), slope=decimal(s, 9), cells=count))
        summary.append(row)
    for suffix, rows in [("", summary), ("-ar", curves)]:
        path = DATA / f"echo-correlation{suffix}.csv"
        with path.open("w", encoding="utf-8", newline="") as out:
            writer = csv.DictWriter(out, dict.fromkeys(k for row in rows for k in row),
                                    lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)
        print(path.name, len(rows))


if __name__ == "__main__":
    generate()
