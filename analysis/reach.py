"""Comparison on trapped spheres. Ordinary quadrature. For certified
enclosures of the B1 limits see tests/check_reach.py.
"""
from pathlib import Path
import csv
from math import sqrt, pi, cos
import numpy as np

DATA = Path(__file__).resolve().parents[1] / 'data'
R0 = 216 / (66 + 6 * sqrt(115))
LAMBDA = R0**2/72
D0 = 2/R0 - 1 + LAMBDA/3

# Suppress the endpoint layer at y=1 for small positive d.
nodes, weights = np.polynomial.legendre.leggauss(224)
q = (1+nodes)/2
u = 1-q**4
y = u*u
measure = 4*weights*q**3


def kernel(lam,d,t=1.):
    # Integrate over 0 < y < t², factoring 1-y first.
    z = (1-t)+t*q**4
    s = z*(2-z)
    return measure*t / np.sqrt(d+s*(1-lam+lam*s*(1-s/3)))


def threshold(lam):
    if not lam:
        return 0.
    lo, hi = 0., lam**2
    while kernel(lam,hi).sum() > pi:
        hi *= 2
    for _ in range(58):
        mid = (lo+hi)/2
        if kernel(lam,mid).sum() > pi:
            lo = mid
        else:
            hi = mid
    return (lo+hi)/2


def process(lam,d):
    delta = kernel(lam,d).sum()-pi
    if delta <= 0:
        return delta, None, None
    lo, hi = 0., 1.
    for _ in range(58):
        t = (lo+hi)/2
        if kernel(lam,d,t).sum() < delta:
            lo = t
        else:
            hi = t
    return delta, t*t, t*t*(kernel(lam,d,t)@y)


def critical_rows():
    for lam in sorted([i/100 for i in range(1,101)]+[.001,.0001,LAMBDA]):
        dc = threshold(lam)
        delta,z,tau = process(lam,dc/4)
        yield lam,dc,dc/lam**2,delta,z,tau,tau/delta**3


def capsule():
    m = kernel(LAMBDA,D0)
    W, T = m.sum(), m@y
    for i in range(201):
        x = i/200
        v = kernel(LAMBDA,D0,sqrt(x))
        tail = x*(v@y)
        a = max(0.,W-v.sum())
        yield x,a,a*180/pi,(1-cos(min(pi,a)))/2,max(0.,T-tail)*R0,tail*R0


def support():
    m = kernel(LAMBDA,D0)
    for j in range(-60,61):
        ell = 10**(j/20)
        D = np.hypot(y,ell)
        yield ell, m@(ell/D), m@(y*y/D), m@D


def save(file,columns,rows):
    with (DATA/file).open("w",encoding="utf-8",newline="") as out:
        writer = csv.writer(out,lineterminator="\n")
        writer.writerow(columns.split())
        for row in rows:
            writer.writerow([format(v,'.17g') if v is not None else '' for v in row])


if __name__ == '__main__':
    save("reach.csv", "x angle_rad angle_deg area_fraction time_elapsed_bound_over_M time_left_bound_over_M",capsule())
    save("reach-joint.csv","ell angular_length tau_over_r0 support",support())
    save("reach-threshold.csv","lambda d_critical d_critical_over_lambda2 excess_at_quarter z_at_quarter time_at_quarter_over_r0 time_ratio_at_quarter",critical_rows())
