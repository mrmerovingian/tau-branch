"""Reproduce the de Sitter null endpoints and the two Kottler feet.
No evolution or finite-amplitude error bounds are inferred from these tables.
"""
import csv
from pathlib import Path
import mpmath as mp

DATA = Path(__file__).resolve().parents[1] / "data"


def causal(chi_deg, eta_deg):
    assert 0 < chi_deg < 180 and -90 < eta_deg < 90
    c, e = chi_deg * mp.degree, eta_deg * mp.degree
    expansion = [2*(mp.sin(e)+s*mp.cos(e)*mp.cot(c)) for s in (1, -1)]
    # Use integer angular separations to keep the lightlike cases exact.
    left, right = 90-eta_deg-chi_deg, chi_deg-eta_deg-90
    assert min(left, right) >= 0
    return [chi_deg, eta_deg, left, right, int(left == 0)+int(right == 0),
            *(v if abs(v)>mp.mpf('1e-35') else mp.mpf(0) for v in expansion),
            (mp.sin(c)/mp.cos(e))**2]


def kottler():
    lam = mp.mpf(1)/72
    F = lambda r: 1-2/r-lam*r**2/3
    fp = lambda r: 2/r**2-2*lam*r/3
    roots = mp.polyroots([-lam/3, 0, 1, -2])
    neg, rb, rc = roots
    assert neg < 0 and 0 < rb < 6 < rc
    k = -fp(rc)/2

    def X(r):
        return mp.fsum(mp.log(abs(r-z))/fp(z) for z in roots)

    def foot(r):
        lo, hi = rb, rc
        x = X(r)
        for _ in range(144):
            mid = (lo+hi)/2
            if X(mid) < -x:
                lo = mid
            else:
                hi = mid
        return (lo+hi)/2

    ri = (rb+min(foot(6),1/mp.sqrt(lam)))/2
    last = foot(ri)
    return rb, rc, ri, k, last, X, foot


def anchors():
    rb, rc, ri, k, last, X, foot = kottler()
    for j in range(41):
        r = 6+(last-6)*j/40
        x = X(r)
        a = mp.exp(-k*x)
        r2 = foot(r)
        yield [r, r2, a, 1/a, rb, rc, ri, last, max(mp.mpf(0),r2-ri)]


def closed():
    # Unit-integral spherical caps. Normalise a_i^3 I/(4 pi)=1 in (L8).
    # Split at the angular threshold so MP quadrature never crosses a kink.
    d = mp.mpf(1)/50
    D = 2*mp.pi/3
    h = d/4
    def weight(z):
        return mp.sin(z*h)**2*mp.exp(-1/(1-z*z)) if z<1 else mp.mpf(0)
    norm = mp.quad(weight,[0,1])
    def cap(delta):
        if delta >= h:
            return mp.mpf(0)
        if delta <= -h:
            return mp.mpf(1)
        cut = abs(delta)/h
        alpha = D+delta
        def frac(z):
            if z==0:
                return mp.mpf('.5')
            return (1-(mp.cos(D)-mp.cos(alpha)*mp.cos(z*h))/(mp.sin(alpha)*mp.sin(z*h)))/2
        full = mp.quad(weight,[0,cut]) if delta<0 else mp.mpf(0)
        return (full+mp.quad(lambda z:frac(z)*weight(z),[cut,1]))/norm
    for j in range(-120,121):
        x=mp.mpf(j)/40
        A=cap((x-2)*d)
        B=cap((x+2)*d)
        C=A-B
        yield [x, A, B, C, C**2/4, -C**2/4]


def save(name, columns, rows):
    def fmt(z):
        return str(z) if type(z) is int else mp.nstr(z,17)
    with (DATA/name).open("w", encoding="utf-8", newline="") as file:
        writer = csv.writer(file, lineterminator="\n")
        writer.writerow(columns.split())
        writer.writerows([fmt(x) for x in row] for row in rows)


if __name__ == "__main__":
    with mp.workdps(50):
        save("visibility.csv", "chi_deg eta_deg left_slack_deg right_slack_deg null_only theta_plus_over_H theta_minus_over_H area_H2_over_4pi",
             (causal(c,e) for c in range(15,166,5) for e in range(-85,1-abs(c-90),5)))
        save("visibility-vacuum.csv", "R0 foot a b r_b r_c r_i R_limit clearance", anchors())
        save("visibility-signal.csv","offset_over_d positive_cap negative_cap phi_over_epsilon Y_plus_over_epsilon2 Y_minus_over_epsilon2", closed())
