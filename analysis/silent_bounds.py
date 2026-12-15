"""Bounds for J = lim δ S in the outgoing flat-wave problem, Python 3.

Run python3 -B analysis/silent_bounds.py. No external packages are used.
All final inequalities use integer intervals. Floating point only proposes
the shooting multiplier, which is exported to allow separate verification.

x = s/N, b = y/N = (2r-v)/N, dτ² ≤ -ds dy, θ ≤ x.  Traverse b from
2 to 4, backwards in time, so x decreases. The functional to maximize is

    4 ∫ f(b/2)² sqrt(-x') / (x+b)² db,   f(t) = sin(π(t-1))^6.

Freeze b in the denominator at the LEFT endpoint c of each cell. For
p = ∫cell f(b/2)^4 db and G_c(z) = (x+c)^-3, z = (x+2)^(-3/2),
the exact optimized cell value after removing 4/sqrt(3) is sqrt(p ΔG).
Cauchy-Schwarz is sharp when dG ∝ f^4 db. This permits limiting endpoints
x = infinity, θ. Strictly timelike finite paths approximate these by
truncating and approximating as necessary.

G'_c(z) = 2H_c(z), H_c(z) = z/(1+t)^4, t = (c-2) z^(2/3) in [0,1].
H'_c = (1-5t/3)/(1+t)^5 is decreasing there. Thus sqrt(H_c(z) z')
is jointly concave. Interpolating optimal paths proves concavity of the
optimized cell value in both endpoints z. A tangent majorizes it globally.
The endpoint slopes are -R H_c and +R H_c, where R = sqrt(p/ΔG).
At a shared node, updating R to R (1+h G_c^(1/3))^4 cancels the slopes
exactly, h the mesh width. Only the terminal tangent remains.
"""
import csv
from math import ceil, comb, isqrt, sqrt
from pathlib import Path

CELLS = 2048
THETAS = ('0', '0.25', '0.5', '1', '2', '4', '8', '16', '32', '64')
FILE = Path(__file__).resolve().parents[1] / 'data' / 'silent-bounds.csv'
S = 10**120
UNIT = (S, S)
ZERO = (0, 0)


# Closed intervals in units of 1/S. Python // rounds toward -infinity.
def add(x, y):
    return x[0] + y[0], x[1] + y[1]


def sub(x, y):
    return x[0] - y[1], x[1] - y[0]


def scale(x, n, d=1):
    assert d > 0
    a, b = x if n >= 0 else x[::-1]
    return a*n//d, -(-b*n//d)


def mul(x, y):
    if min(x[0], y[0]) >= 0:
        return x[0]*y[0]//S, -(-x[1]*y[1]//S)
    p = [a*b for a in x for b in y]
    return min(p)//S, -(-max(p)//S)


def div(x, y):
    assert x[0] >= 0 and y[0] > 0
    return x[0]*S//y[1], -(-x[1]*S//y[0])


def icbrt(n):
    assert n >= 0
    if not n:
        return 0
    a = 1 << ((n.bit_length()+2)//3)
    while True:
        b = (2*a + n//(a*a))//3
        if b >= a:
            assert a**3 <= n < (a+1)**3
            return a
        a = b


def atan_inverse(k):
    total, power, i = ZERO, k, 0
    while True:
        term = scale(UNIT, 1, power*(2*i+1))
        if term[1] <= 1:
            return add(total, (-1, 1))
        total = (add if i % 2 == 0 else sub)(total, term)
        power *= k*k
        i += 1


def sine(x):
    # 0 <= x <= π/2. Alternating series, stop before a term <= 1/S.
    total, term, i = ZERO, x, 0
    x2 = mul(x, x)
    while term[1] > 1:
        total = (add if i % 2 == 0 else sub)(total, term)
        term = scale(mul(term, x2), 1, (2*i+2)*(2*i+3))
        i += 1
    return add(total, (-1, 1))


def masses(n):
    """Exact Fourier primitive of sin^24, bounded using Machin's identity."""
    assert n % 4 == 0
    pi = sub(scale(atan_inverse(5), 16), scale(atan_inverse(239), 4))
    inv_pi = div(UNIT, pi)
    quarter = [sine(scale(pi, 2*j, n)) for j in range(n//4+1)]
    positive = quarter + quarter[-2:0:-1]
    wave = positive + [scale(x, -1) for x in positive]
    coeffs = [(-1)**k * comb(24, 12-k) for k in range(1, 13)]
    assert len(wave) == n
    dc = scale(UNIT, comb(24, 12), n)
    prev, result = ZERO, []
    for j in range(1, n+1):
        s = ZERO
        for k, c in enumerate(coeffs, 1):
            s = add(s, scale(wave[(k*j) % n], c, k))
        val = scale(add(dc, mul(inv_pi, sub(s, prev))), 2, 2**24)
        assert val[0] > 0
        result.append(val)
        prev = s
    exact = 2*comb(24, 12)*S//2**24
    assert sum(v[0] for v in result) <= exact <= sum(v[1] for v in result)
    return result


def propose(p, theta):
    h, end = 2/len(p), (theta+4)**-3
    weights = [(a+b)/(2*S) for a, b in p]
    lo, hi = 0., sqrt(sum(weights)/end)
    # No root/monotonicity assumption is used for the certificate.
    for _ in range(52):
        mid = (lo+hi)/2
        R, g = mid, 0.
        for w in weights:
            s = g + w/(R*R)
            q = 1 + h*s**(1/3)
            g, R = s/q**3, R*q**4
        if g > end:
            lo = mid
        else:
            hi = mid
    return ceil(hi * (1+1e-9) * 10**14)


def certificate(p, theta_quarters, seed):
    """Endpoint tangent for the upper bound and the same path for the lower."""
    R = scale(UNIT, seed, 10**14)
    g = lo = hi = ZERO
    for w in p:
        reward = div(w, R)
        s = add(g, div(reward, R))
        root = icbrt(s[0]*S*S), icbrt(s[1]*S*S)+1
        q = add(UNIT, scale(root, 2, len(p)))
        q2 = mul(q, q)
        # Actual integrand is at least q^-2 times the frozen one on the cell.
        lo, hi = add(lo, div(reward, q2)), add(hi, reward)
        g, R = div(s, mul(q2, q)), mul(R, mul(q2, q2))

    # The shot ends no earlier than θ. The terminal gradient R H_4(z)
    # times Z-z is <= R (Z²-z²) <= 16 R (G_4(Z)-G_4(z)), Z=(θ+2)^(-3/2).
    # Indeed H_4(z) <= z, and d(z²)/dG_4 = ((x+4)/(x+2))^4 <= 16.
    residual = sub(scale(UNIT, 4**3, (theta_quarters+16)**3), g)
    assert residual[0] >= 0
    hi = add(hi, scale(mul(R, residual), 16))
    r = isqrt(3*S*S)
    factor = div(scale(UNIT, 4), (r, r+1))
    return mul(factor, lo)[0], mul(factor, hi)[1]


def decimal(number):
    return f'{number//10**14}.{number%10**14:014d}'


def main():
    if not __debug__:
        raise RuntimeError('Run without -O')
    p = masses(CELLS)
    rows = []
    for theta in THETAS:
        quarters = int(float(theta)*4)
        seed = propose(p, quarters/4)
        lower, upper = certificate(p, quarters, seed)
        unit = S//10**14
        lo, hi = lower//unit, -(-upper//unit)
        gap = -(-(hi-lo)*10**14//lo)
        assert 0 < lo <= hi and gap < 10**11
        if quarters == 4:
            # Trial x=1+2(4-b) has x+b>=5 and ∫f² db=2*C(12,6)/2^12.
            assert (25*lo*2**12)**2 > 32*(2*comb(12, 6)*10**14)**2
        row = theta, CELLS, decimal(seed), decimal(lo), decimal(hi), decimal(gap)
        rows.append(row)
        print(*row)
    with FILE.open('w', newline='', encoding='ascii') as out:
        writer = csv.writer(out, lineterminator='\n')
        writer.writerow(('theta', 'cells', 'shoot', 'J_lo', 'J_hi', 'relative_gap'))
        writer.writerows(rows)


if __name__ == '__main__':
    main()
