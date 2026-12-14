"""Independent constraint integration in log2(log(v)) and a window check."""
import csv
import math as m
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/'analysis'))
from strip_limit import certificate


def slope(t, r, z, p):
    x = 2**t
    dx = x*m.log(2)
    dlam = dx*x**p*m.exp(-4*x)
    psi = -.05*m.exp(-2*x)
    dpsi = -2*dx*psi
    dr = -z*dlam
    dchi = (dpsi-psi*dr/r)/m.sqrt(r*r+4*m.pi*psi**2/3)
    return dr, 4*m.pi*r*dchi*dchi/dlam


def verify(rows):
    p = int(rows[0]['p'])
    h = 1/512
    r, z = 1.5, 1.
    err = 0.
    for j, row in enumerate(rows):
        assert int(row['log_v']) == 2**j
        assert 1.48 < r <= 1.5 and float(row['Z_lower']) <= z <= float(row['Z_upper'])
        err = max(err, abs(r-float(row['R'])), abs(z-float(row['Z'])))
        analytic = (2**j-1, j*m.log(2), 1-2**(-j))[p]
        assert abs(.01*analytic-float(row['input_integral'])) < 1e-14
        if j == len(rows)-1:
            break
        for i in range(512):
            t = j+i*h
            a, b = slope(t, r, z, p)
            c, d = slope(t+h/3, r+h*a/3, z+h*b/3, p)
            e, f = slope(t+2*h/3, r+h*(c-a/3), z+h*(d-b/3), p)
            g, k = slope(t+h, r+h*(a-c+e), z+h*(b-d+f), p)
            r += h*(a+3*c+3*e+g)/8
            z += h*(b+3*d+3*f+k)/8
    return err


def window(x, n):
    return m.exp(-x)*(-m.expm1(-x)/x)**n


if __name__ == '__main__':
    certificate()
    with (ROOT/'data'/'strip-limit.csv').open() as f:
        data = list(csv.DictReader(f))
    assert len(data) == 21
    error = max(verify([r for r in data if int(r['p']) == p]) for p in range(3))
    assert error < 5e-10
    # For Y(v)=v^(-N-1), the logarithmic window on the full axis has area ln A.
    for n in (2, 3, 5):
        for a in (3., 32.):
            x = [m.exp(i/64) for i in range(-2560, 641)]
            weights = [window(t, n)-window(t*a, n) for t in x]
            assert min(weights) >= -3e-15
            assert abs(m.fsum(weights)/64-m.log(a)) < 2e-13
    print('Проверено 21 значение и 6 окон. Максимальное расхождение', error)
