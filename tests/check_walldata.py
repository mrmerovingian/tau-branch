"""Rational bounds at the entrance to the time-symmetric wall. See notes/walldata.md."""
from fractions import Fraction as F
from functools import lru_cache
from math import factorial


M, B, DEGREE = 10**25, 10**65, 240
N = 10**6  # inverse mesh spacing
R0 = F("1.05053721967"), F("1.05053721992")
P0 = F(".26747478924"), F(".26747479093")


@lru_cache(maxsize=None)
def ramp(i, n):
    """M*S(i/n), within two integer units. Cache only the transition."""
    if 2*i > n:
        return M-ramp(n-i, n)
    a, b = n*(n-2*i), i*(n-i)  # log odds against S
    if a >= 64*b:
        return 0
    t = B
    for j in range(DEGREE, 0, -1):
        t = B + (a*t)//(j*b)
    return (M*B)//(B+t)


def step(i, n):
    return 0 if i <= 0 else M if i >= n else ramp(i, n)


def rhs(i, r, b):
    # y=i/(2N), all state variables scaled by M, coefficient by 10M.
    assert 0 < r < 11*M//10 and 0 <= b < 3*M//10
    c = 11*(step(i-80000, 40000)-step(i-240000, 40000))
    return -b-(c*r)//(10*M), r-r**5//(100*M**4)+(c*b)//(10*M)


def initial():
    r, b = M, 0
    for i in range(200000):
        dr, db = rhs(2*i, r, b)
        dr, db = rhs(2*i+1, r+dr//(2*N), b+db//(2*N))
        r += dr//N
        b += db//N
    total = sum(((2*N+i)*(M-step(i, 18000)))**2 for i in range(1, 20000, 2))
    return F(r, M), F(b, M), F(total, N*(2*N*M)**2)


def check():
    assert N == 10**6
    assert F(8, 3)**64 > M and DEGREE+2 > 128
    assert F(3**64, B)+F(2*64**(DEGREE+1), factorial(DEGREE+1)) < F(1, M)
    h, L = F(1, N), F("2.1")
    assert F("2.2")+F(".2")*L*F("1.4") < F("2.8")
    assert 440+2*F("2.2")*F("1.4")+L*F("2.8")+F(".04")*F("1.4")**2 < 453
    # e^.42 < 1.53, by a geometric bound from term 2.
    assert 1+F(".42")+F(".42")**2/2/(1-F(".42")/3) < F("1.53")
    dx, dj = F("1e-10"), F("2e-10")
    assert F("1.53")*(h*h*(F(453, 8)+L*F("2.8")/2)+F(400000, M)) < dx
    a = F("1.01")
    assert F(".02")+8*a+12*a*a/F(".009") < 1370
    assert h*h*1370/8+F(1, M) < dj
    r, b, j = initial()
    assert r > dx and b > dx and 0 < j-dj < j+dj < (a**3-1)/3
    t = F("1.2")
    sine = sum((-1)**k*t**(2*k+1)/factorial(2*k+1) for k in range(20))
    for sign in (-1, 1):
        s = sine if sign < 0 else sine+t**41/factorial(41)
        rb = s/(r-sign*dx)
        e = (r+sign*dx)**2+(b+sign*dx)**2
        mass_ratio = rb**2/a*(e*a**3+(r-sign*dx)**6/100*(j+sign*dj-(a**3-1)/3))
        assert R0[0] < a*rb < R0[1]
        assert P0[0]**2 < 1-mass_ratio < P0[1]**2
    print("R0 and p0 enclosed by rational intervals", R0, P0)


if __name__ == "__main__":
    check()
