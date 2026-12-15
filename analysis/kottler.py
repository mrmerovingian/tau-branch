"""Two multipliers in (42), for B=2, rho=1/2, Lambda=1/5."""
import csv
import json
import math
from pathlib import Path

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
LIMIT = 4 - 2 * math.log(2)
LAMBDA_L = math.log(2) - 3/40
LAMBDA_R = math.log(2) - 3/10


def branch(start, stop, threshold):
    z, w = np.polynomial.legendre.leggauss(96)
    r = (start + stop + (stop - start) * z) / 2
    w *= (stop - start) / 2
    f = 2 * ((.5/r)**2 + (1 - .5/r)**2) if stop == 1 else np.full_like(r, 2.)
    c = 1 - .2*r*r
    a = (c/(r*f))**2
    p = w @ (f*a)
    n = w @ (f*a*a)

    def evaluate(lam):
        delta = max(0., threshold - lam)
        if not delta:
            return 0., float(w @ f), 0.
        lo, hi = 0., 1.
        for _ in range(64):
            mu = (lo + hi) / 2
            drop = mu * (w @ (f*a/np.sqrt(1 + mu*mu*a)))
            if drop > delta:
                hi = mu
            else:
                lo = mu
        mu = (lo + hi) / 2
        value = w @ (f/np.sqrt(1 + mu*mu*a))
        approx = delta**2/(2*p) + n * delta**4/(8*p**4)
        return mu, float(value), float(approx)
    return evaluate


def calculate():
    left = branch(.5, 1., LAMBDA_L)
    right = branch(1., 2., LAMBDA_R)
    grid = sorted([i/1000 for i in range(390, 661)] + [LAMBDA_R, LAMBDA_L])
    for lam in grid:
        mu_l, left_j, series_l = left(lam)
        mu_r, right_j, series_r = right(lam)
        j = left_j + right_j if lam < LAMBDA_L else LIMIT
        yield dict(lam=lam, mu_l=mu_l, mu_r=mu_r, J=j, coeff=2*math.sqrt(j),
                   loss=LIMIT-j, loss4=series_l + series_r)


if __name__ == "__main__":
    table = list(calculate())
    with (ROOT/'data/kottler.csv').open('w', encoding='utf-8', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=list(table[0]), lineterminator='\n')
        writer.writeheader()
        writer.writerows(table)
    payload = json.dumps(table, allow_nan=False, separators=(',', ':'))
    (ROOT/'assets/kottler-data.js').write_text('window.kottlerData='+payload+';\n',
                                               encoding='utf-8')
    print(len(table), "rows, threshold", LAMBDA_L, "J at threshold", LIMIT)
