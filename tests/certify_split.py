"""Certified sign change of C=B(0) in notes/regular-collapse.md.

Run python3 -B tests/certify_split.py, no dependencies outside the project.
All endpoints are integers in units of 10^-120. No floating point estimates,
uniqueness assumption or numerical root search enter the sign check.
"""

import sys
from fractions import Fraction
from math import comb, factorial, isqrt
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'analysis'))
from silent_bounds import S, UNIT, ZERO, add, sub, scale, mul, div, atan_inverse, sine

PANELS, DEG = 128, 24
N = PANELS*DEG
PI = sub(scale(atan_inverse(5), 16), scale(atan_inverse(239), 4))


def log_ratio():
    # ln(3/2) = 2 atanh(1/5); dominate the remainder by a geometric series.
    x = ZERO
    for j in range(1, 61, 2):
        x = add(x, scale(UNIT, 2, j*5**j))
    return add(x, (0, scale(UNIT, 3, 5**61)[1]))


def root(x):
    return isqrt(x[0]*S), isqrt(x[1]*S)+1


def expm1(x):
    # Horner to degree 32. |exp(xi)|<2 throughout the real Taylor interval.
    assert -S//2 <= x[0] <= x[1] <= S//2
    y = ZERO
    for j in range(32, 0, -1):
        y = scale(mul(x, add(UNIT, y)), 1, j)
    rem = scale(UNIT, 2, factorial(33))[1]
    return add(y, (-rem, rem))


def weights():
    # Integrate the Newton forward interpolant on nodes 0,...,DEG exactly.
    # binom(x,k) multiplies the k-th forward difference.
    p, w = [1], [Fraction(0)]*(DEG+1)
    for k in range(DEG+1):
        avg = sum(Fraction(c*DEG**j, j+1) for j, c in enumerate(p))/factorial(k)
        for i in range(k+1):
            w[i] += avg*(-1)**(k-i)*comb(k, i)
        p = [x-k*y for x, y in zip([0]+p, p+[0])]
    for j in range(DEG+1):
        assert sum(v*i**j for i, v in enumerate(w)) == Fraction(DEG**j, j+1)
    return w


def nodes():
    # g'^2=36 pi^2(sin^10-sin^12), mean D=36 pi^2*84/4096.
    # J(s) is the integral of g'^2/D from 0 to s.
    c = [(-1)**k*((4*comb(10, 5-k) if k <= 5 else 0)-comb(12, 6-k))
         for k in range(7)]
    assert c[0] == 84 and 84*36*256 == 189*4096
    quarter = [sine(scale(PI, i, N)) for i in range(N//2+1)]
    positive = quarter + quarter[-2:0:-1]
    wave = positive + [scale(x, -1) for x in positive]
    inv = div(UNIT, scale(PI, 84))
    w = weights()
    for i in range(N+1):
        s = ZERO
        for k in range(1, 7):
            s = add(s, scale(wave[(2*k*i) % (2*N)], c[k], k))
        J = add(scale(UNIT, i, N), mul(s, inv))
        square = mul(wave[i], wave[i])
        g = mul(mul(square, square), square)
        weight = w[i % DEG] if i < N else Fraction(0)
        if i and i % DEG == 0:
            weight += w[DEG]
        yield J, scale(g, weight.numerator, weight.denominator*PANELS)


def coefficient(a, table):
    L = log_ratio()
    D = scale(mul(PI, PI), 189, 256)
    A = root(div(scale(L, 3), D))
    b = sub(UNIT, a)
    sa, sb = root(a), root(b)
    total = ZERO
    for J, wg in table:
        first = mul(sa, expm1(mul(L, mul(a, J))))
        second = mul(sb, expm1(mul(L, add(a, mul(b, J)))))
        total = add(total, mul(wg, sub(first, second)))

    # On a complex disk of radius 1/16 around s in [0,1], both trig
    # functions are bounded by cosh(pi/16) <= 1/(1-1/50) < 1.03.
    # |J'| <= (4096/84) 1.03^12 < 70, hence |J| <= 1+70/16 < 6.
    # Both exponent arguments have modulus < 3. The integrand, including
    # g and both signed terms, is bounded by 2*1.03^6*(3^3+1) < 100.
    # By Cauchy, |f^(d+1)|/(d+1)! <= 100*16^(d+1). Every nodal distance
    # is <=1/PANELS; the interpolation bound integrates over total length 1.
    assert 5*PI[1] < 16*S and 2*L[1] < S
    assert 4096*103**12 < 70*84*100**12 and 56*103**6 < 100**7
    err = scale(UNIT, 100*16**(DEG+1), PANELS**(DEG+1))[1]
    return scale(mul(A, add(total, (-err, err))), 6, 8)


def main():
    if not __debug__:
        raise RuntimeError('Run without -O')
    table = list(nodes())
    for i, sign in ((8500843280953336, -1), (8500843280953337, 1)):
        lo, hi = coefficient(scale(UNIT, i, 10**16), table)
        unit = S//10**21
        l, h = lo//unit, -(-hi//unit)
        assert l <= h and min(l*sign, h*sign) > 0
        print(f'a=0.{i}: C in [{l}, {h}] * 10^-21')


if __name__ == '__main__':
    main()
