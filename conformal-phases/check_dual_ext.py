"""Рациональный сертификат для F'(x) при x >= 3. Только стандартная библиотека."""
from fractions import Fraction as Q
from math import isqrt

if not __debug__:
    raise RuntimeError("Нужны включённые проверки assert")

SCALE = 1 << 24


def lower(x):
    """Нижняя граница квадратного корня с ошибкой меньше 1/SCALE."""
    a = x * (SCALE * SCALE)
    return Q(isqrt(a.numerator // a.denominator), SCALE)


def upper(x):
    return lower(x) + Q(1, SCALE)


def box(x0, x1, s0, s1):
    """Верхняя граница 2SvJ на прямоугольнике. y=x*s, R=1+x."""
    r0, r1 = 1 + x0, 1 + x1
    d0, d1 = x0*s0/r0, x1*s1/r1
    aa, bb = s0*(1-s0), s1*(1-s1)
    assert s1 <= Q(1, 2) or s0 >= Q(1, 2)
    X0, X1 = x0*x0*min(aa, bb)/r0, x1*x1*max(aa, bb)/r1
    K1 = 1 / lower(lower(1+X0))
    v0 = d0 / (upper(1-d0)+upper(1+X1/2))
    v1 = 1 - lower(1-d1)
    b = 1 + 3*X1/4
    j1 = K1 - 2*v0 - d0*(1+x0*s0)/(2*b*upper(b))
    if j1 >= 0:
        return 2*K1*K1*v1*j1
    return 2*(1/r1 + v0*v0)*v0*j1


def finite():
    n = 64
    edges = list(map(Q, (3, Q(7, 2), 4, 5, 8, 16, 32)))
    results = []
    for x0, x1 in zip(edges, edges[1:]):
        # Округляем каждую верхнюю границу вверх до миллионной.
        cells = [box(x0, x1, Q(i,n), Q(i+1,n)) for i in range(n)]
        m = sum(-((-v*10**6)//1) for v in cells)
        q = Q(m, n*10**6)
        assert q < -Q(1, 125)
        results.append(m)
    print("Верхние числители 2∫SvJ ds при знаменателе", n*10**6, results)


def tail():
    # R>=33. Логарифмический член убывает. exp(4)>33 по шести членам.
    from math import factorial
    assert sum(Q(4**j, factorial(j)) for j in range(6)) > 33
    assert Q(4, 2*34) < Q(3,50)
    assert 1/lower(Q(33)) + 1/(2*lower(Q(33*32))) < Q(1,5)
    assert Q(31*32, 33**2) > Q(9,10)
    assert Q(9,20)*(Q(4,5)**4 - Q(3,5)**4) > Q(3,25)


def universal():
    # Два целых числителя L* из независимого check_dual_cert.py.
    lo, hi = Q(1245697612271, 2**42), Q(1245729654847, 2**42)
    n = 12
    log_lo = 2*sum(Q(1, (2*j+1)*3**(2*j+1)) for j in range(n))
    log_hi = log_lo + Q(2, (2*n+1)*3**(2*n+1))*Q(9,8)
    assert Q(4260,100000) < 4*(lo + Q(5,2) - 4*log_hi)
    assert 4*(hi + Q(5,2) - 4*log_lo) < Q(4263,100000)
    print("Совместно с check_dual_cert.py получаем 0.04260 < K* < 0.04263")


if __name__ == "__main__":
    finite()
    tail()
    universal()
