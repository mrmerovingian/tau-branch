"""Phase memory in flat FLRW. Run python3 -B tests/check_phase_memory.py.

SymPy checks the EKG identities. Probabilities use mpmath and independent
unit-variance Gaussian readings with equal priors. Integer threshold tests
use rational bounds only. J=100 and j=0,...,N-1 unless otherwise indicated.
"""
from fractions import Fraction as Q
from math import factorial

import mpmath as mp
import sympy as sp


def zero(expr):
    assert sp.simplify(expr) == 0, expr


def dynamics():
    T = sp.Symbol('T', positive=True)
    phi, v, H = sp.symbols('phi v H', real=True)
    star = 1+phi**4/16
    F = -phi**3/2
    V = 3*star**2-phi**6/8
    zero(F+2*star.diff(phi))
    zero(V.diff(phi)-3*phi**3*(phi**2-4)**2/32)
    slow = 1/sp.sqrt(1+T)
    scale = sp.exp(T-1/(16*(1+T)))
    hubble = star.subs(phi, slow)
    zero(slow.diff(T)-F.subs(phi, slow))
    zero(scale.diff(T)/scale-hubble)
    zero(3*hubble**2 - slow.diff(T)**2/2 - V.subs(phi, slow))
    zero(hubble.diff(T)+slow.diff(T)**2/2)
    zero(slow.diff(T, 2)+3*hubble*slow.diff(T)+V.diff(phi).subs(phi, slow))

    # Off the Friedmann constraint the residual is exactly proportional to it.
    constraint = 3*H**2-v**2/2-V
    w = v-F
    dw = -3*H*v - V.diff(phi) - F.diff(phi)*v
    decay = 3*H + F.diff(phi) + F*(v+F)/(2*(H+star))
    zero((H+star)*(dw+decay*w) + F*constraint)
    print('Exact FLRW solution and the transverse w equation: OK')

    # On the fast branch x=A exp(-3T), and d/dT = -3x d/dx.
    x, B, C = sp.symbols('x B C')
    fast = x+B*x**3+C*x**5

    def dt(expr):
        return -3*x*expr.diff(x)

    velocity = dt(fast)
    hf = sp.sqrt((velocity**2/2+V.subs(phi, fast))/3)
    kg = dt(velocity)+3*hf*velocity+V.diff(phi).subs(phi, fast)
    poly = kg.series(x, 0, 7).removeO().expand()
    zero(poly.coeff(x, 3)-(54*B-sp.Rational(21, 4)))
    b = sp.Rational(7, 72)
    zero(poly.subs(B, b)-(180*C-sp.Rational(17, 4))*x**5)
    values = {B: b, C: sp.Rational(17, 720)}
    zero(poly.subs(values))
    zero((velocity+3*fast).subs(values) + 7*x**3/12 + 17*x**5/60)
    zero((dt(hf)+velocity**2/2).subs(values).series(x, 0, 8).removeO())
    print('Fast-branch expansion: phi=x+7*x^3/72+17*x^5/720+O(x^7)')


def atan_sum(inv, n):
    return sum(Q((-1)**k, inv**(2*k+1)*(2*k+1)) for k in range(n+1))


# Machin's identity. Odd truncations are lower bounds, even ones upper.
PI_LO = 16*atan_sum(5, 11)-4*atan_sum(239, 10)
PI_HI = 16*atan_sum(5, 10)-4*atan_sum(239, 11)


def centered_squared_bound(S, n, pi):
    # (Phi(sqrt(S))-1/2)^2 = S/(2 pi) * (integral_0^1 exp(-S t^2/2) dt)^2.
    # Odd/even Taylor polynomials bound the exponential pointwise.
    series = sum((-S/2)**k/((2*k+1)*factorial(k)) for k in range(n+1))
    assert series > 0
    return S*series**2/(2*pi)


def verify_minimum(start, N, percent):
    # Outward rounding of the harmonic sum. Use monotonicity in S before
    # evaluating bounds at the two rational endpoints.
    scale = 10**20
    floors = sum(scale//i for i in range(start, start+N-1))
    upper_before = Q(floors+N-1, scale)
    lower_after = Q(floors+scale//(start+N-1), scale)
    target = (Q(percent, 100)-Q(1, 2))**2
    assert centered_squared_bound(upper_before, 26, PI_LO) < target
    assert centered_squared_bound(lower_after, 25, PI_HI) > target


def probabilities(J, first):
    start = 1+J+first

    def probability(N):
        S = mp.digamma(start+N)-mp.digamma(start)
        return mp.erfc(-mp.sqrt(S/2))/2

    print(f'J={J}, first j={first}, sigma=1')
    for N in (1, 100, 1000, 10000):
        S = mp.fsum(1/mp.mpf(i) for i in range(start, start+N))
        direct = (1+mp.erf(mp.sqrt(S/2)))/2
        assert abs(direct-probability(N)) < mp.mpf('1e-52')
        print(f'N={N:5d} Popt={mp.nstr(direct, 24)}')
    for percent in (95, 99):
        p = mp.mpf(percent)/100
        z = mp.sqrt(2)*mp.erfinv(2*p-1)
        # Integral comparison for sum_{i=start}^{start+N-1} 1/i gives
        # (start-1)*(exp(z^2)-1) <= N_min <= ceil(start*(exp(z^2)-1)).
        ratio = mp.expm1(z*z)
        lo, hi = 0, int(mp.ceil(start*ratio))
        while hi-lo > 1:
            mid = (hi+lo)//2
            if probability(mid) < p:
                lo = mid
            else:
                hi = mid
        assert (start-1)*ratio <= hi <= mp.ceil(start*ratio)
        assert probability(hi-1) < p <= probability(hi)
        verify_minimum(start, hi, percent)
        print(f'{percent}% N_min={hi}, P(N-1)={mp.nstr(probability(hi-1), 20)}, '
              f'P(N)={mp.nstr(probability(hi), 20)}, limit N/J={mp.nstr(ratio, 22)}')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run without -O.')
    dynamics()
    with mp.workdps(60):
        probabilities(100, 0)
        probabilities(100, 1)
