"""Fixed HJD prediction for 3C 273. Standard library, no network required."""
import csv
from collections import defaultdict
from fractions import Fraction
from json import loads
from math import atan, cos, exp, fsum, log, log1p, pi, sin, sqrt
from pathlib import Path
from random import Random
from sys import argv
from urllib.request import urlopen

if __package__:
    from . import holdout as ho
else:
    import holdout as ho


DATA = Path(__file__).resolve().parents[1] / "data"
DAY = 86400
EPOCH = 1565*DAY+73650
PHASE = 245
STEP = 200
KERNELS = (("white", 0), ("ou", 1), ("ou", 24), ("ou", 96),
           ("smooth", 24), ("smooth", 96))
TRIALS = (1, 6, 288, 1728)
RHOS = (0, 1, 3)
SIMS, SEED = 16384, 330273
ENDPOINT = "https://mast.stsci.edu/tesscut/api/v0.1/sector?ra=187.27791587&dec=2.05238861"


def write(suffix, rows):
    with (DATA / f"forecast{suffix}.csv").open("w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def coverage():
    # Same-band adjacent mid-exposure pairs, difference times exact to
    # published HJD precision. A switch must not intersect the pair interval.
    with (DATA / "dense-observed.csv").open() as f:
        ztf = list(csv.DictReader(f))
    rows = []
    for band in ("g", "r"):
        centers = sorted((Fraction(r["hjd"])-2458000)*DAY-EPOCH for r in ztf if r["band"] == band)
        assert all(Fraction(r["exptime"]) == 30 for r in ztf if r["band"] == band)
        for window in (600, 1800):
            pairs = [(a-15, b+15) for a, b in zip(centers, centers[1:]) if 0 < b-a <= window]
            half = DAY//2
            crossed = sum(a//half != b//half for a, b in pairs)
            clearance = min(min(a % half, -b % half) for a, b in pairs)
            assert not crossed and clearance > 0
            rows.append(dict(band=band, window=window, frames=len(centers),
                             pairs=len(pairs), crossed=crossed, clearance=float(clearance)))
    return rows


def tail(t, df):
    """One-sided Student tail at nonnegative t by the cosine integral."""
    assert t >= 0 and df >= 1
    x = atan(sqrt(df)/t) if t else pi/2
    def integral(y):
        m = df-1
        value = y if m % 2 == 0 else 1-cos(y)
        for j in range(m % 2 + 2, m+1, 2):
            value = ((j-1)*value-sin(y)**(j-1)*cos(y))/j
        return value
    return .5*integral(x)/integral(pi/2)


def critical(df, trials):
    low, high = 0., 100.
    assert tail(high, df) < .05/trials
    for _ in range(54):
        mid = (low+high)/2
        if trials*tail(mid, df) > .05:
            low = mid
        else:
            high = mid
    return high


def fraction(time):
    d = abs((time-EPOCH+DAY/4) % DAY-DAY/2)
    return min(1., max(0., .5+(DAY/4-d)/STEP))


def dot(v, w):
    return fsum(x*y for x, y in zip(v, w))


def norm(x):
    return sqrt(dot(x, x))


def orthogonal(y, a):
    b = dot(y, a)
    return [x-v*b for x, v in zip(y, a)]


class Forecast:
    def __init__(self, series, idx):
        chosen = ho.blocks(series, 91, idx=idx)
        self.group = [b for b in chosen if b.info[PHASE] > 0.]
        root = [sqrt(b.info[PHASE]) for b in self.group]
        self.d = len(root)
        self.info = dot(root, root)
        self.a = [v/sqrt(self.info) for v in root]
        self.z = [b.scores[PHASE]/v for b, v in zip(self.group, root)]
        self.weights = [[(t, w/v) for t, w in b.frame_weights(PHASE)]
                        for b, v in zip(self.group, root)]
        self.partial = [[(f, w) for t, w in row if 0 < (f := fraction(t)) < 1]
                        for row in self.weights]
        self.bound = norm([fsum(abs(w)*(1-f) for f, w in row) for row in self.partial])
        for row, v in zip(self.weights, root):
            assert abs(fsum(w*fraction(t) for t, w in row)-v) < 1.e-11

    def response(self, alpha):
        # Exact log flux of a partially covered exposure. Separate the
        # linear contrast in log-space from the partial-exposure correction.
        b = log1p(alpha)
        return [sqrt(self.info)*a*b + fsum(w*(log1p(alpha*f)-b*f) for f, w in row)
                for a, row in zip(self.a, self.partial)]

    def statistics(self, alpha=0, sign=1):
        x = [v+sign*c for v, c in zip(self.z, self.response(alpha))]
        fitted = dot(self.a, x)/sqrt(self.info)
        se = norm(orthogonal(x, self.a))/sqrt(self.info*(self.d-1))
        return fitted, se, fitted/se

    def crossing(self, limit, sign):
        # sign=+1: add signal until detection. sign=-1: subtract a
        # hypothetical signal until the residual rejects it from below.
        def passes(alpha):
            b, se, _ = self.statistics(alpha, sign)
            return sign*b > limit*se
        if passes(0.):
            return 0.
        lo, hi = 0., 1.
        assert passes(hi)
        for _ in range(54):
            mid = (lo+hi)/2
            if passes(mid):
                hi = mid
            else:
                lo = mid
        return hi

    def shape(self, kernel, hours):
        cov = ho.covariance(self.weights, kernel, max(1, hours), int(kernel == "white"))
        L = ho.cholesky(cov)
        variance = dot([dot(row, self.a) for row in cov], self.a)
        logdet = 2*fsum(log(row[-1]) for row in L)
        g = exp((logdet-self.d*log(variance))/(2*(self.d-1)))
        return cov, variance, logdet, g


def limits(series):
    results, models = [], []
    for idx in ho.STARS:
        f = Forecast(series, idx)
        b, se, score = f.statistics()
        factors = []
        for kind, h in KERNELS:
            _, var, det, g = f.shape(kind, h)
            models.append(dict(idx=idx, kind=kind, hours=h, variance=var, logdet=det, g=g))
            factors.append(g)
        for rho in RHOS:
            g = min(factors)/sqrt(1+rho)
            for m in TRIALS:
                limit = critical(f.d-1, m)/g
                slack = sqrt(f.info)-(1+limit/sqrt(f.d-1))*f.bound
                assert slack > 0
                results.append(dict(idx=idx, tests=m, rho=rho, d=f.d, info=f.info,
                                    b=b, se=se, t=score, g=g, critical=limit,
                                    upper=f.crossing(limit, -1), injection=f.crossing(limit, 1),
                                    slack=slack))
    return results, models


def injection(f):
    rows = []
    for i in range(201):
        alpha = i/10000.
        b, se, t = f.statistics(alpha)
        rows.append(dict(alpha=alpha, b=b, se=se, t=t))
    return rows


def power(f, results):
    """Model sensitivity, plug-in scale based on the nine observed scores.

    Couple simulations by using the same standard normals. For the extra
    variance take one random component aligned with the registered template.
    """
    rows = []
    limits = {(r["tests"], r["rho"]): r["critical"] for r in results if r["idx"] == 0}
    amplitudes = [0., .0005, .001, .002, .003, .005, .01, .02]
    signals = [f.response(alpha) for alpha in amplitudes]
    along = [dot(f.a, z) for z in signals]
    residuals = [orthogonal(z, f.a) for z in signals]
    initial = norm(orthogonal(f.z, f.a))
    naive = critical(f.d-1, 1)
    for model, hours in KERNELS:
        cov, var, _, _ = f.shape(model, hours)
        scale = initial/sqrt(sum(cov[j][j] for j in range(f.d))-var)
        lower = ho.cholesky(cov)
        rng = Random(SEED)
        counts = defaultdict(int)
        for _ in range(SIMS):
            z = [rng.gauss(0, 1) for _ in f.a]
            x = [scale*dot(row, z) for row in lower]
            u = dot(x, f.a)
            r = orthogonal(x, f.a)
            noise = rng.gauss(0, 1)*scale*sqrt(var)
            denom = [sqrt(fsum((a+b)**2 for a, b in zip(r, w))/(f.d-1)) for w in residuals]
            for rho in RHOS:
                center = u+sqrt(rho)*noise
                for j, b in enumerate(along):
                    value = (b+center)/denom[j]
                    counts[rho,j,0] += value > naive
                    counts[rho,j,1] += value > limits[1,rho]
                    counts[rho,j,1728] += value > limits[1728,rho]
        for rho in RHOS:
            for j, alpha in enumerate(amplitudes):
                rows.append(dict(kind=model, hours=hours, rho=rho, alpha=alpha,
                                 scale=scale, trials=SIMS, naive=counts[rho,j,0],
                                 fixed=counts[rho,j,1], family=counts[rho,j,1728]))
    return rows


def main():
    if "--mast" in argv:
        with urlopen(ENDPOINT, timeout=30) as response:
            print("Current TESScut coverage:", loads(response.read())["results"])
    assert EPOCH % DAY == (PHASE+.5)*DAY/288
    obs = ho.observations()
    # The phase is frozen. Audit its origin using only the earlier sector.
    score, info = ho.sector_stats(ho.blocks(obs[46], 46))
    assert ho.selected(score, info) == PHASE
    write("-coverage", coverage())
    results, kernels = limits(obs[91])
    write("", results)
    write("-kernels", kernels)
    f = Forecast(obs[91], 0)
    write("-injection", injection(f))
    print("Fixed forecast:", results[0], flush=True)
    write("-power", power(f, results))


if __name__ == "__main__":
    main()
