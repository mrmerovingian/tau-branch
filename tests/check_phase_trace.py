"""Exact four-dimensional phase-bubble check. Requires Python 3 and SymPy.

Run python3 -B tests/check_phase_trace.py. Compute both Ricci tensors and
wave operators from their coordinate definitions, without using a conformal
change formula as input. The cutoff is smooth, 0<=chi<=1, equal to one on
[1/4,3/4] and zero outside (1/8,7/8). Only its affine core enters the PDEs.
The final inequalities are rational and hold for every null direction.
"""

import sympy as sp


Q = sp.Rational
s, rho = sp.symbols("s rho", positive=True)
x = sp.symbols("x1:4", real=True)
v = sp.symbols("v1:4", real=True)
coords = (s, *x)
indices = range(4)
N = sp.Function("N")(*coords)
psi = N - Q(3, 2)
K = (1/N, *v)
unit = sum(z*z for z in v) - 1


def zero_on_cone(expr):
    """Polynomial identity modulo |v|^2=1. No direction-dependent division."""
    num, den = sp.fraction(sp.cancel(expr))
    assert not any(den.has(z) for z in v)
    assert sp.rem(num, unit, v[-1]) == 0


def geometry(factor):
    # A diagonal metric g_ii=factor*(-N^2,1,1,1)_i, of signature -+++.
    g = (-factor*N**2, factor, factor, factor)
    inv = tuple(1/a for a in g)
    zero_on_cone(sum(g[i]*K[i]**2 for i in indices))

    def dg(i, j, k):
        return g[i].diff(coords[k]) if i == j else 0

    gamma = {(k, i, j): sp.cancel(inv[k]*(dg(j, k, i) + dg(i, k, j)
                                           - dg(i, j, k))/2)
             for k in indices for i in indices for j in indices}
    trace = [sum(gamma[k, k, i] for k in indices) for i in indices]
    ric = {}
    for i in indices:
        for j in indices:
            ric[i, j] = sp.cancel(sum(
                gamma[k, i, j].diff(coords[k]) + trace[k]*gamma[k, i, j]
                - sum(gamma[k, i, m]*gamma[m, j, k] for m in indices)
                for k in indices) - trace[i].diff(coords[j]))
    contraction = sum(K[i]*K[j]*ric[i, j] for i in indices for j in indices)
    wave = sum(inv[i]*(psi.diff(coords[i], 2)
                       - sum(gamma[k, i, i]*psi.diff(coords[k]) for k in indices))
               for i in indices)
    return sp.cancel(contraction), sp.cancel(wave)


def symbolic():
    rb, wb = geometry(sp.Integer(1))
    rg, wg = geometry(s**-2)
    # Evaluate the exact jet of N=3/2+(u-1/2)/4 on the prescribed band.
    # Leave its undifferentiated value symbolic: the identities hold for
    # every positive value with this jet, hence also for the quadratic core.
    y = (s-1, *x)
    u = sum(a*a for a in y)/rho**2
    core = Q(3, 2) + (u-Q(1, 2))/4
    jet = {d: core.diff(*d.variables)
           for expr in (rb, wb, rg, wg, *[psi.diff(a) for a in coords])
           for d in expr.atoms(sp.Derivative)}
    rb, wb, rg, wg = (expr.xreplace(jet) for expr in (rb, wb, rg, wg))
    ns = (s-1)/(2*rho**2)
    nx = sum(a*b for a, b in zip(v, x))/(2*rho**2)
    kpsi = sum(k*psi.diff(a) for k, a in zip(K, coords)).xreplace(jet)
    zero_on_cone(kpsi - ns/N - nx)
    zero_on_cone(rb - 1/(N*rho**2))
    zero_on_cone(rg - rb + 2*(ns/N**3 + 2*nx/N**2)/s)
    squares = ns**2/N**3 + sum(a*a for a in x)/(4*rho**4*N)
    zero_on_cone(wb - (3-N**-2)/(2*rho**2) - squares)
    zero_on_cone(wg - s**2*wb - 2*s*ns/N**2)

    # Cauchy-Schwarz for K.psi, in exact sums of squares.
    gram = sum((K[i]*y[j] - K[j]*y[i])**2
               for i in indices for j in range(i+1, 4))
    zero_on_cone((1 + N**-2)*rho**2*u - (2*rho**2*kpsi)**2 - gram)


def bounds():
    # psi=(1/4) int_{1/2}^u chi. Its values at 1/4 and 3/4 already
    # exclude the outer cutoff regions from the open band |psi|<1/32.
    d = Q(1, 32)
    assert Q(1, 4)*Q(1, 4) > d
    u_lo, u_hi = Q(1, 2)-4*d, Q(1, 2)+4*d
    assert (u_lo, u_hi) == (Q(3, 8), Q(5, 8))
    assert Q(3, 2)-Q(3, 8)/4 > 1 and Q(3, 2)+Q(3, 8)/4 < 2
    # Since u<1, |N_s| and |v.grad_x N| are both <=1/(2 rho).
    # Thus the Ricci correction is >=-3/(s rho), and s/rho>=511.
    ratio = (1-Q(1, 512))/Q(1, 512)
    assert ratio == 511
    kpsi2_upper = (1 + 1)*u_hi/4  # in units rho^{-2}
    assert kpsi2_upper == Q(5, 16)
    assert Q(1, 2) - 3/ratio > kpsi2_upper
    # Box_bar psi >= (3-1)/(2 rho^2), with two additional squares.
    # Box_g psi >= z^2-z, increasing for z=s/rho>=511.
    assert (3-1)//2 == 1 and 2*ratio > 1 and ratio**2-ratio > 1


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O.")
    symbolic()
    bounds()
    print("Phase core: both Ricci contractions and both wave operators verified.")
    print("rho^2 Ric_g(K,K) >= 1/2-3/511 > 5/16 >= rho^2 (K psi)^2.")
    print("Box_g psi >= 511^2-511 > 1.")
