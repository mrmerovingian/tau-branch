"""Dependence of the receiver on the last incoming characteristic of its parent."""
import csv
from fractions import Fraction as Q
from math import isqrt, sqrt
from pathlib import Path
from autonomy import K, S, early_eta, integral, root, speed2

OUT = Path(__file__).resolve().parents[1] / 'data' / 'causal-exit.csv'
LEVELS = (.01, .05, .1, 1., 2., 10., 20., 100., 1000., 10000.)
AH = root(lambda a: speed2(a, 'qos')-1, 1, 1.58)
ETA_H = early_eta(AH, 'qos', 2048)
ETA_S = early_eta(S, 'qos', 2048)
VC = 1+ETA_H


def nec_lower_bound():
    """Exact lower sum, 64 intervals, for every NEC-preserving exterior in §2."""
    n, scale = 64, 10**12
    k, s = Q(213, 100), Q(2)
    total = 0
    for j in range(1, n+1):
        y = j/(n*s)
        h2 = k/s**6 + k*(1-2/s**3)*y**3
        total += isqrt(scale**2*h2.denominator//h2.numerator)
    return Q(total, scale*n*s)


def duration(lam, n=4096):
    def integrand(y):
        z = (S*y)**3
        window = (1-z)**4*(5+4*z+z*z)/5
        return 1/sqrt(K*y**3*(1-y**3)+lam*window)
    return integral(integrand, 1/S, n)


def critical(target):
    # D_h is strictly decreasing in lambda.
    return root(lambda lam: target-(ETA_S-ETA_H)-duration(lam, 2048), .001, 1.e5)


def window(end, u):
    return max(0., min(end, VC-u)-max(0., end-1+u))


def row(lam):
    ds = duration(lam)
    end = ETA_S+ds
    dh = end-ETA_H
    ext = inner = None
    if 3*lam*S**6 > K:
        ext = S/(1-sqrt(K/(3*lam*S**6)))**(1/6)
    if 16*lam*S**3 > 5*K:
        # The sign of rho+p inside the ball as a function of z=(S/A)^3.
        def residual(z):
            poly = (1-z)**3*(16+18*z+6*z*z)
            return K*(1-2*z/S**3)-lam*S**3*poly/5
        inner = S/root(residual, 0., 1.)**(1/3)
    return dict(lambda_eff=lam, d_switch=ds, eta_infty=end, d_h=dh,
                center_width=window(end, 0.), u_overlap=max(0., 1-dh/2),
                u_forever=max(0., 1-dh), latest_052=end+.52-1, latest_005=end+.05-1,
                nec_ext_radius=ext, nec_int_radius=inner,
                delay_direct=1-.04-end, delay_shifted=1+.24-.04-end)


if __name__ == '__main__':
    bound = nec_lower_bound()
    assert bound > Q('2.0036')
    print('D_s >=', float(bound), 'with exterior NEC')
    print('D_h = 2 or 1 at lambda =', critical(2), critical(1))
    rows = [row(lam) for lam in LEVELS]
    with OUT.open('w', encoding='utf-8', newline='') as f:
        writer = csv.DictWriter(f, rows[0].keys(), lineterminator='\n')
        writer.writeheader()
        for record in rows:
            writer.writerow({k:format(v,'.12g') if v is not None else '' for k,v in record.items()})
