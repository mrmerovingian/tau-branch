"""Radial causal reach of expanding homogeneous balls. Time in R_b/c."""
import csv
from math import asinh, exp, fsum, inf, log, sqrt
from pathlib import Path

K = 2.13
LAMBDA = .01
S = 2.
MODELS = ('qos', 'lambda', 'future')
OUT = Path(__file__).resolve().parents[1] / 'data' / 'autonomy.csv'


def root(f, a, b):
    if f(a) > 0:
        a, b = b, a
    assert f(a) < 0 < f(b)
    for _ in range(60):
        m = (a+b)/2
        if f(m) > 0:
            b = m
        else:
            a = m
    return (a+b)/2


def integral(f, b, n):
    """Composite Simpson integral from 0 to b, after removing endpoint poles."""
    assert n > 0 and n % 2 == 0
    dx = b/n
    return dx/3 * (f(0) + f(b) + fsum((2 if i%2 == 0 else 4)*f(i*dx)
                                       for i in range(1, n)))


def hubble2(y, model):
    """H^2 on expansion as a function of inverse surface radius y=1/A."""
    if model == 'future' and y < 1/S:
        z = (S*y)**3
        return K*y**3*(1-y**3) + LAMBDA*(1-16*z/5+3*z**2-z**4+z**6/5)
    lam = LAMBDA if model == 'lambda' else 0.
    return (1-y**3)*(lam+(K+lam)*y**3)


def speed2(a, model):
    return a*a*hubble2(1/a, model)


def clock(a, model, n=512):
    if model == 'future' and a > S:
        return clock(S, 'qos') + integral(
            lambda z: 1/sqrt(hubble2(exp(-z)/S, model)), log(a/S), n)
    lam = LAMBDA if model == 'lambda' else 0.
    x = sqrt((a**3-1)/(K+2*lam))
    return 2*asinh(sqrt(lam)*x)/(3*sqrt(lam)) if lam else 2*x/3


def early_eta(a, model, n):
    # y=1-s^2 removes the square-root pole at the bounce.
    assert model != 'future' or a <= S
    lam = LAMBDA if model == 'lambda' else 0.

    def integrand(s):
        y = 1-s*s
        return 2/sqrt((1+y+y*y)*(lam+(K+lam)*y**3))

    return integral(integrand, sqrt(1-1/a), n)


def remaining(a, model, n=512):
    if model == 'qos':
        return inf
    if a < S:
        return remaining(S, model, n) + early_eta(S, model, n)-early_eta(a, model, n)
    return integral(lambda y: 1/sqrt(hubble2(y, model)), 1/a, n)


def summary(model, n=2048):
    assert model in MODELS
    lam = LAMBDA if model == 'lambda' else 0.
    crossing = lambda a: speed2(a, model)-1
    peak = (8*(K+lam)/(K+sqrt(K*K-32*lam*(K+lam))))**(1/3)
    inner, outer = root(crossing, 1, peak), root(crossing, peak, S)
    u_min = 1/sqrt(speed2(peak, model))
    limit = remaining(1, model, n)
    time = lambda a: clock(a, model, n)

    def reach(distance):
        if model == 'qos':
            a = root(lambda x: early_eta(x, model, n)-distance, 1, 10)
        else:
            a = cutoff(limit-distance)
        return time(a)

    def cutoff(distance):
        return root(lambda x: distance-remaining(x, model, n), S, 100)

    late = model != 'qos'
    cosmo = root(crossing, 6, 12) if late else None
    center = cutoff(1) if late else None
    return dict(model=model, lambda_eff=LAMBDA if late else 0.,
                r_minus=inner, r_plus=outer, t_minus=time(inner), t_plus=time(outer),
                early_u_min=u_min, early_fraction=1-u_min**3,
                eta_infty=limit if late else None, t_hit=reach(1), t_reply=reach(2),
                r_cosmo=cosmo, t_cosmo=time(cosmo) if late else None,
                d_at_cosmo=remaining(cosmo, model, n) if late else None,
                t_round_limit=time(cutoff(2)) if late else None,
                r_center_limit=center, t_center_limit=time(center) if late else None,
                t_088_limit=time(cutoff(.12)) if late else None)


if __name__ == '__main__':
    rows = [summary(m) for m in MODELS]
    with OUT.open('w', newline='', encoding='utf-8') as file:
        writer = csv.DictWriter(file, rows[0].keys(), lineterminator='\n')
        writer.writeheader()
        for row in rows:
            writer.writerow({k: format(v, '.12g') if isinstance(v, float) else v
                             for k, v in row.items()})
            print(row['model'], 'center cutoff', row['t_center_limit'] or 'infinite')
