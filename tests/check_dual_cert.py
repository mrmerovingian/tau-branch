"""Сертификат для M=1, rho=1/2. Python 3 + NumPy. Запуск без -O.

Целое x кодирует x/UNIT. Все границы округляются наружу. Вещественная
операция sqrt даёт только кандидата, который проверяется целочисленно.
Доказательство квадратурной оценки и описание сетки в notes/dual-cert.md.
"""
from math import isqrt
import numpy as np

if not __debug__:
    raise RuntimeError("Для проверки нужны включённые assert")

UNIT = 1 << 24
D = 3 * UNIT // 4
BLOCK = 32


def low(x, y):
    return x * y // UNIT


def high(x, y):
    return (x * y + UNIT - 1) // UNIT


def divlow(x, y):
    return (x * UNIT) // y


def divhigh(x, y):
    return (x * UNIT + y - 1) // y


def root(x):
    a = x * UNIT
    k = np.sqrt(a).astype(np.int64)
    assert np.all(k * k <= a) and np.all((k + 1) * (k + 1) > a)
    return k


def nodes():
    """Ограждение 16 значений sin² θ четырьмя делениями углов пополам."""
    pairs = [(UNIT // 2, UNIT // 2)]
    for _ in range(4):
        new = []
        for lo, hi in pairs:
            p = isqrt((UNIT - hi) * UNIT)
            q = isqrt((UNIT - lo) * UNIT) + 1
            new.extend([((UNIT - q) // 2, (UNIT - p + 1) // 2),
                        ((UNIT + p) // 2, (UNIT + q + 1) // 2)])
        pairs = new
    return pairs


NODES = nodes()


def box(z, Z, h, H, second=False, flux=False):
    """[z,Z] × [h,H]. Ограждения A, A_h, по запросу верх A_hh."""
    t = UNIT // 4
    r, R = t + z + h, t + Z + H
    d, D1 = divlow(z, t + z + H), divhigh(Z, t + Z + h)
    e, E = root(UNIT - D1), root(UNIT - d) + 1
    x, X = divlow(low(4*z, h), r), divhigh(high(4*Z, H), R)
    k = low(4*d, divlow(t + z, t + z + H))
    K = high(4*D1, divhigh(t + Z, t + Z + h))
    g = G = v = V = w = W = s5 = 0
    for c, C in NODES:
        b, B = root(UNIT + low(x, c)), root(UNIT + high(X, C)) + 1
        g += divlow(UNIT, B)
        G += divhigh(UNIT, b)
        v += divlow(d, B + E)
        V += divhigh(D1, b + e)
        b3, B3 = low(low(b, b), b), high(high(B, B), B)
        w += divlow(c, B3)
        W += divhigh(C, b3)
        if second:
            s5 += divhigh(high(C, C), low(b3, low(b, b)))

    # Поправка 1/UNIT к каждому среднему перекрывает ошибку квадратуры.
    g, G = g // 16 - 1, (G + 15) // 16 + 1
    v, V = np.maximum(v // 16 - 1, 0), (V + 15) // 16 + 1
    w = low(k, np.maximum(w // 16 - 1, 0)) // 2
    W = (high(K, (W + 15) // 16 + 1) + 1) // 2  # w ≤ -G_h ≤ W
    u, U = np.maximum(g - V, 0), G - v
    s, S = low(u, u) + low(v, v), high(U, U) + high(V, V)
    if flux:
        return low(low(u,u),s), high(high(U,U),S)
    a, A = low(s, s), np.minimum(high(S, S), UNIT)
    j, J = g - 2*V - high(2*R, W), G - 2*v - low(2*r, w)
    p, P = divlow(low(2*s, v), R), divhigh(high(2*S, V), r)
    ah = low(j, np.where(j < 0, P, p))
    AH = high(J, np.where(J < 0, p, P))
    if not second:
        return a, A, ah, AH
    # A_hh = 2/R [v² J²/R − S(w + 3v/(2R))J + S v J_h].
    jj = np.maximum(-j, J)
    F5 = (s5 + 15) // 16 + 1
    JH = 3*W + divhigh(V, r) + (high(3*R, high(high(K, K), F5)) + 1)//2
    term = divhigh(high(high(V, V), high(jj, jj)), r)
    term += high(high(S, W + divhigh(3*V, 2*r)), np.maximum(-j, 0))
    term += high(high(S, V), JH)
    return divhigh(2*term, r)


def coarse():
    den = 256  # ширина 1/256, N=192
    dx = UNIT // den
    z = np.arange(3 * den // 4, dtype=np.int64)[:, None] * dx
    h = np.arange(15 * den // 4, dtype=np.int64)[None, :] * dx
    mass = change = 0
    for row in np.split(z, len(z) // BLOCK):
        _, a, _, ah = box(row, row+dx, h, h+dx)
        mass += int(np.sum(a.max(axis=1)))
        change += int(np.sum(np.maximum(ah.max(axis=1), 0)))
    assert 100 * mass < 33 * den * UNIT and 100 * change < 11 * den * UNIT
    print("∫ sup A, ∫ sup (A_h)₊ ≤", mass, change, " /", den * UNIT)


def prefix(a):
    return np.pad(a.cumsum(axis=1), ((0, 0), (0, 1)))


def suffix(a):
    return np.append(a[::-1].cumsum()[::-1], 0)


def parameter_cells():
    den, n = 1024, 768
    dx = UNIT // den
    z = np.arange(n, dtype=np.int64) * dx
    mass, slope = (np.empty((n, n+1), dtype=np.int64) for _ in range(2))
    for m in range(0, n, BLOCK):
        th = z[m:m+BLOCK, None]
        h, H = np.maximum(th-dx-z, 0), np.maximum(th+dx-z, 0)
        _, a, al, ah = box(z, z+dx, h, H)
        mass[m:m+BLOCK], slope[m:m+BLOCK] = prefix(a), prefix(ah)
        # Для C=0 производная по l имеет переменную верхнюю границу l.
        j, rows = np.arange(m, m+BLOCK), np.arange(BLOCK)
        left = prefix(al)[rows,j] + np.minimum(al[rows,j], 0)
        right = slope[j,j] + np.maximum(ah[rows,j], 0)
        assert np.all(left[(j > 0) & (j < 506)] > 0)
        assert np.all(right[j >= 524] < 0)

    # Строгая вогнутость на оставшихся ячейках.
    j = np.arange(506, 524)
    th = z[j,None]
    h, H = np.maximum(th-dx-z, 0), np.maximum(th+dx-z, 0)
    ahh = box(z, z+dx, h, H, second=True)
    _, _, _, end_term = box(th, th+dx, 0, 0)
    d2 = den * end_term[:,0] + prefix(ahh)[np.arange(len(j)), j+1]
    assert 20 * int(d2.max()) < -den*UNIT
    print("max L'' на 18 ячейках ≤", d2.max(), "/", den*UNIT)

    a_min, a_max, _, _ = box(z[::-1], z[::-1]+dx, z, z+dx)
    worst = -den * UNIT
    for m in range(0, n, BLOCK):
        h = z[m:m+BLOCK, None]
        _, A, _, AH = box(z, z+dx, h, h+dx)
        for ii in range(len(h)):
            i = m+ii
            j = np.arange(i, n)
            end, l = n-i, j-i
            lm, lp = np.maximum(l-1, 0), l+1
            pos = suffix(np.maximum(AH[ii, :end], 0))
            neg = np.append(suffix(np.minimum(AH[ii, :end-1], 0)), 0)
            upper_l = mass[j, lp] + suffix(A[ii, :end])[lm]
            ratio = root((upper_l + 3*den-1)//(3*den)) + 1
            dc = den * (high(ratio, a_max[n-1-i]) - a_min[i]) + pos[lm] + neg[lp]
            dt = np.maximum.reduce([slope[j,lm], slope[j,l], slope[j,lp]])
            worst = max(worst, int(np.maximum.reduce(np.minimum(dc, dt))))
    assert worst < 0
    print("max min двух производных ≤", worst, "/", den*UNIT)


def witness():
    den = 1024
    dx = UNIT // den
    z = np.arange(3*den//4, dtype=np.int64)*dx
    a, _, _, _ = box(z, z+dx, np.maximum(UNIT//2-z-dx,0), np.maximum(UNIT//2-z,0))
    lo = int(a.sum())
    assert 100 * lo > 28 * den * UNIT
    # (√.28+√3)² > 5.1
    assert 4*28*300 > (510-28-300)**2
    print("L(.5) ≥", lo, "/", den*UNIT)


def remaining_parameter():
    den = 1 << 18
    dx = UNIT // den
    z = np.arange(3*den//4, dtype=np.int64) * dx
    left, right = 132560, 132588
    for k in (left, right):
        h = z[k-1::-1]
        a, A, ah, AH = box(z[:k], z[:k]+dx, h, h+dx)
        if k == left:
            assert int(ah.sum()) > 0
            r, R, _, _ = box(z[k:], z[k:]+dx, 0, 0)
            lo = int(a.sum() + r.sum())
            hi = int(A.sum() + R.sum())
            # Касательная к L в левой точке лежит выше графика.
            hi += ((right-left) * int(AH.sum()) + den-1)//den
        else:
            assert int(AH.sum()) < 0
    assert 283238*den*UNIT < 10**6*lo <= 10**6*hi < 283247*den*UNIT
    # B^(1/4) / rho = sqrt(8 (sqrt L + sqrt 3)).
    s = isqrt(3*UNIT*UNIT)
    p = isqrt(lo*UNIT//den)
    q = isqrt(hi*UNIT//den)+1
    assert 425605**2*UNIT < 8*(p+s)*10**10
    assert 8*(q+s+1)*10**10 < 425607**2*UNIT
    print("l* ∈", (left,right), "/", den)
    print("L* ∈", (lo,hi), "/", den*UNIT)
    print("4.25605 < B^(1/4) / rho < 4.25607")
    # Atom fraction: tail ∫_l^D A(z,0)dz, atom=(L-tail)/(L+√(3L)).
    # The lower estimate drops [left,right], the upper estimate retains it.
    unit = den*UNIT
    tail_low = int(r[right-left:].sum())
    tail_high = int(R.sum())
    qmin = lo - tail_high
    qmax = hi - tail_low
    divisor_hi = hi + isqrt(3*hi*unit) + 1
    divisor_lo = lo + isqrt(3*lo*unit)
    assert 0 < qmin < qmax < divisor_lo
    assert qmin*10**6 > 183664*divisor_hi and qmax*10**6 < 183698*divisor_lo
    assert 88530*unit < 4*10**5*qmin < 4*10**5*qmax < 88545*unit
    assert 869296**2*den < (left+den//4)*10**12 < (right+den//4)*10**12 < 869358**2*den
    assert (lo, hi) == (1245697612271, 1245729654847) and unit == 2**42
    # D = ∫_0^a f_P² (f_P² + f_W²) dz at the true (unknown) l*.
    low_d,high_d = box(z,z+dx,np.maximum(left*dx-z-dx,0),
                       np.maximum(right*dx-z,0),flux=True)
    lo_d,hi_d = int(low_d.sum()),int(high_d.sum())
    assert 0<lo_d<=hi_d<lo
    inward_low = 10**6-(2*10**6*hi_d+divisor_lo-1)//divisor_lo
    inward_high = 10**6-2*10**6*lo_d//divisor_hi
    assert 2*10**6*hi_d < (10**6-596160)*divisor_lo
    assert 2*10**6*lo_d > (10**6-596254)*divisor_hi
    print("D numerator bounds:",lo_d,hi_d,"denominator",unit)
    print("Inward flux × 10^6 between",inward_low,inward_high)
    print("Tail numerator bounds:", tail_low, tail_high, "denominator", unit)
    print("Atom × 10^6 between", 10**6*qmin//divisor_hi, (10**6*qmax+divisor_lo-1)//divisor_lo)
    print("Radius × 10^6 between", isqrt(10**12*(left+den//4)//den), isqrt(10**12*(right+den//4)//den)+1)


if __name__ == "__main__":
    coarse()
    witness()
    parameter_cells()
    remaining_parameter()
