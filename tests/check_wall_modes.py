"""Exact spectral certificates, then an independent check of the plot (SymPy)."""
import csv
import math
from pathlib import Path

import sympy as s


root = s.sqrt(2)
k = 1 + root
R = s.Rational


def sign(x):
    """Use rational comparisons in Q(sqrt(2))."""
    x = s.expand(x)
    b = x.coeff(root)
    a = x - root*b
    assert a.is_Rational and b.is_Rational
    if a*b >= 0:
        return int(s.sign(a + b))
    return int(s.sign(a)*s.sign(a*a - 2*b*b))


def coeff_signs(expr, y, l, r):
    """Signs of (1+t)^n P((l+r*t)/(1+t)), exactly, in ascending order."""
    c = s.Poly(s.expand(expr), y).all_coeffs()[::-1]
    n = len(c) - 1
    d = [sum(c[j]*math.comb(j, i)*l**(j-i) for j in range(i, n+1))*(r-l)**i
         for i in range(n+1)]
    return [sign(sum(d[j]*math.comb(n-j, i-j) for j in range(i+1)))
            for i in range(n+1)]


def klt():
    # Wick rotate the reduced Hamiltonian (17) of gr-qc/0001041.
    p, H, lam, dl, d = s.symbols("p H lam dl d", nonzero=True)
    Q = 1 + p**2/(2*d)
    dQ = 2*lam*(Q - 1)
    dH = H**2 - 1 - p**2/2
    a2Vp = p*(lam + 2*H)
    a2Vpp = dl + lam**2 + 2*dH - 4*H**2
    u = -H + dQ/(2*Q) + p*(a2Vp - 3*p*H)/(2*d)
    mass = a2Vpp + 3*p**2/2 + d + 3 - (a2Vp - 3*p*H)**2/(2*d)
    w = lam/Q

    def dz(x):
        return x.diff(H)*dH + x.diff(p)*p*lam + x.diff(lam)*dl

    assert s.cancel(u**2 - dz(u) + Q*mass - w**2 - dz(w) - d*Q) == 0


def spectral():
    y = s.symbols("y", real=True)
    v = (1 - y**2)/(2*y)
    b = (1 + y**2)/(2*y)
    P = 4*y**2 - (1 - y**2)**2
    X = (k + y)*b**3/(1 - v**2)**2
    N = 6*y*(k+y)*(1+y**2)**3 - P**2
    D = X - R(1, 3)
    dz = -P/(2*(1+y**2))
    A = s.expand(P*N.diff(y) - 2*P.diff(y)*N)
    B = s.expand(4*(1+y**2)*N)
    assert s.cancel(D - N/(3*P**2)) == 0
    assert s.cancel(2*D*A + B*dz*D.diff(y)) == 0
    # 20*2*(1+y^2)*B^2*(partner - 71/20)
    gap = 2*(1+y**2)*(20*A**2 - 71*B**2) + 20*P*(A.diff(y)*B - B.diff(y)*A)
    # X > 10/3, equivalent to Q > 0.90
    q_test = 3*y*(k+y)*(1+y**2)**3 - 5*P**2
    assert s.cancel((3*X - 10)*P**2 - 2*q_test) == 0
    cut = [R(2, 5), R(3, 5), s.Integer(1), R(5, 2)]
    for i, j in zip(cut, cut[1:]):
        for test in (gap, q_test):
            assert min(coeff_signs(test, y, i, j)) == 1
    # QL from H = -tanh(z) - y'/(k+y), cleared of its positive denominator.
    H = -v - dz/(k+y)
    QL = H**2 - 1/(3*X)
    HN = (y*y - 1)*(1+y*y)*(k+y) + y*P
    G = 3*(1+y*y)*HN**2 - 2*y*(k+y)*P**2
    assert s.cancel(12*y*y*(k+y)**2*(1+y*y)**3*QL - G) == 0
    assert coeff_signs(G, y, cut[0], cut[-1]) == [1]*3 + [-1]*3 + [1]*5
    bounds = (67051607, 67051608, 101570856, 101570857)
    assert [sign(G.subs(y, R(m, 10**8))) for m in bounds] == [1, -1, -1, 1]
    assert sign(G.subs(y, 1)) == -1
    print("KLT: Q > 9/10, partner > 71/20. Lee-Weinberg: two simple zeros.")


def top():
    # Independently bracket a maximum of the original potential.
    u = s.symbols("u", real=True)
    den = 1 + u**2
    co, si = (u**2-1)/den, -2*u/den
    L = 1-k*co-si
    V = L*(co**2-si**2) + 3*((co-k)**2 - (si-1)**2)
    left, right = -R(59992, 10**6), -R(59991, 10**6)
    dV = s.cancel(den**4 * V.diff(u))
    assert sign(dV.subs(u, left)) == 1 and sign(dV.subs(u, right)) == -1
    # beta=-3 V_{phi phi}/V at the root. Here (dphi/du)^2=8/(den^2 L).
    top_mass = -3*L*den**2*V.diff(u, 2)/8
    for test in (L, V, top_mass - R(557, 100)*V, R(558, 100)*V - top_mass):
        assert min(coeff_signs(s.cancel(test*den**5), u, left, right)) == 1
    print("Hawking-Moss: 5.57 < -3 V''/V < 5.58, hence 1 + 5 negative modes.")


def plot():
    path = Path(__file__).resolve().parents[1]/"data"/"wall-modes.csv"
    with path.open(encoding="utf-8", newline="") as src:
        rows = list(csv.reader(src))
    assert rows.pop(0) == ["z", "a", "p2", "Q", "QL", "W", "partner"]
    assert len(rows) == 801
    for j, row in enumerate(rows):
        z = (j-400)/100
        v = math.tanh(z)
        y = math.sqrt(1 + v*v) - v
        k0 = 1 + math.sqrt(2)
        a = math.sqrt(1 - v*v)/(k0+y)
        X = (k0+y)*(1+v*v)**1.5/(1-v*v)**2
        Q = 1 - 1/(3*X)
        H = -v + y*(1-v*v)/(math.sqrt(1+v*v)*(k0+y))
        # Build the potentials directly from D, D', D''.
        T = 2*v/(1+v*v)
        D = X - 1/3
        dD = X*(3*T-H)
        ddD = X*(1 + 1/X - 6*T*H + 6 + 3*T*T)
        partner = ddD/(2*D) - (dD/(2*D))**2
        W = dD*dD/(2*D*D) - partner - 3*Q
        expected = (z, a, 2/X, Q, H*H - 1/(3*X), W, partner)
        assert len(row) == len(expected)
        assert all(math.isclose(float(x), y0, rel_tol=1e-12, abs_tol=2e-13)
                   for x, y0 in zip(row, expected)), row
    print("Verified 801 profile samples independently.")


if __name__ == "__main__":
    klt()
    spectral()
    top()
    plot()
