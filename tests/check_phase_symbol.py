"""Exact real symbol identities for notes/phase-rigidity.md and its FLRW check.

Run python3 -B tests/check_phase_symbol.py with SymPy. The symbol convention
is partial -> xi, without the Fourier factor i. No restriction is imposed
on the real vector w or on the ten entries of a symmetric metric variation.
"""
import sympy as sp


C = sp.diag(-1, 1, 1, 1)  # also C^{-1}
ind = range(4)
t, r = sp.symbols('t r', real=True)
xi = sp.Matrix([t, r, 0, 0])
w = sp.Matrix(sp.symbols('w0:4', real=True))
a = xi.dot(C*xi)
z = xi.dot(w)


def zero(expr):
    entries = expr if isinstance(expr, sp.MatrixBase) else (expr,)
    for item in entries:
        reduced = sp.cancel(item)
        assert reduced == 0, reduced


def symmetric(name):
    return sp.Matrix(4, 4, lambda i, j: sp.Symbol(
        f'{name}{min(i, j)}{max(i, j)}', real=True))


def connection(h):
    return {(k, i, j): C[k, k]*(xi[i]*h[k, j]+xi[j]*h[k, i]-xi[k]*h[i, j])/2
            for k in ind for i in ind for j in ind}


def ric(L):
    return sp.Matrix(4, 4, lambda i, j:
                     sum(xi[k]*L[k, i, j]-xi[j]*L[k, i, k] for k in ind))


def quad(L, M):
    # Ordered contraction, not its symmetrization.
    return sum(w[i]*w[j]*(L[k, k, b]*M[b, i, j]-L[k, j, b]*M[b, i, k])
               for i in ind for j in ind for k in ind for b in ind)


def gauge(l):
    return xi*l.T + l*xi.T


def symbol():
    h = symmetric('h')
    b = h*C*xi
    H = (C*h).trace()
    L = connection(h)
    R = ric(L)
    zero(2*R - (xi*b.T + b*xi.T - a*h - H*xi*xi.T))
    v = h*w
    zero(4*quad(L, L) - (2*z*H*b.dot(w)-a*H*v.dot(w)
         - z**2*(C*h*C*h).trace()-2*b.dot(w)**2+2*a*v.dot(C*v)))

    # Mixed terms for a general h, so these hold also with h replaced by s.
    l = sp.Matrix(sp.symbols('l0:4', real=True))
    ell = C*l
    G = connection(gauge(l))
    for k, i, j in G:
        zero(G[k, i, j] - ell[k]*xi[i]*xi[j])
    zero(ric(G))
    zero(quad(G, G))
    zero(quad(G, L) - (xi.dot(ell)*w.dot(R*w) - z*w.dot(R*ell)))
    zero(quad(L, G) + z*w.dot(R*ell))

    # Away from a=0 the remainder is already linear in R.
    zero(h - gauge((b-H*xi/2)/a) + 2*R/a)
    print('Ricci symbol, ordered gauge contractions and non-null splitting: OK')

    # Near a nonzero null covector t,r are both nonzero. There is no 1/a.
    l0 = h[0, 0]/(2*t)
    l = sp.Matrix([l0] + [(h[0, i]-xi[i]*l0)/t for i in range(1, 4)])
    s = (h-gauge(l)).applyfunc(sp.cancel)
    zero(s[0, :])
    zero(ric(connection(s)) - R)
    Hs = -2*R[0, 0]/t**2
    bs = sp.Matrix([0] + [2*R[0, i]/t + xi[i]*Hs for i in range(1, 4)])
    a_s = xi*bs.T + bs*xi.T - Hs*xi*xi.T - 2*R
    zero(Hs - (C*s).trace())
    zero(bs - s*C*xi)
    zero(a_s - a*s)

    # Build the non-screen part from R alone: s_1i=b_i/r, and the
    # transverse trace is Hs-s_11. The complement is trace free on {2,3}.
    rest = sp.zeros(4)
    for i in range(1, 4):
        rest[i, 1] = rest[1, i] = bs[i]/r
    rest[2, 2] = rest[3, 3] = (Hs-rest[1, 1])/2
    screen = sp.zeros(4)
    screen[2, 2] = (h[2, 2]-h[3, 3])/2
    screen[3, 3] = -screen[2, 2]
    screen[2, 3] = screen[3, 2] = h[2, 3]
    zero(s-rest-screen)
    zero((screen*rest).trace())
    norm2 = (screen*screen).trace()
    zero(norm2 - (h[2, 2]-h[3, 3])**2/2 - 2*h[2, 3]**2)

    # Each summand in remainder is linear in R times a linear form in h.
    vs = s*w
    remainder = (2*z*Hs*bs.dot(w) - Hs*w.dot(a_s*w)
                 - z**2*(rest*s).trace() - 2*bs.dot(w)**2
                 + 2*vs.dot(C*a_s*w))
    zero(4*quad(connection(s), connection(s)) + z**2*norm2 - remainder)
    mixed = xi.dot(C*l)*w.dot(R*w) - 2*z*w.dot(R*C*l)
    zero(4*quad(L, L) + z**2*norm2 - remainder - 4*mixed)
    print('Temporal gauge, transverse trace-free square and full factorization: OK')


def flrw():
    T = sp.Symbol('T', real=True)
    phi = sp.Symbol('phi', real=True)
    psi = sp.exp(-T)
    scale = sp.exp(T)*sp.exp(-psi**2/8)
    H = 1 + psi**2/4
    V = 3 + phi**2 + 3*phi**4/16
    velocity = psi.diff(T)
    zero(scale.diff(T)/scale - H)
    zero(3*H**2 - velocity**2/2 - V.subs(phi, psi))
    zero(H.diff(T) + velocity**2/2)
    zero(psi.diff(T, 2) + 3*H*velocity + V.diff(phi).subs(phi, psi))
    print('FLRW scale factor, both Friedmann equations and Klein-Gordon: OK')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run without -O.')
    symbol()
    flrw()
