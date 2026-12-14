"""Рациональный сертификат нижней границы D − 2χ_s для трёх горизонтов."""
from fractions import Fraction as Q
from math import comb, isqrt

from transit import save

SCALE = 10**15
N = 16
CORNER_Q, CORNER_S = Q(15,16), Q(13,16)
LIMIT = Q(1,25)


def down(x):
    return Q(isqrt(x.numerator*SCALE**2//x.denominator),SCALE)


def up(x):
    return down(x)+Q(1,SCALE)


def pi_interval():
    # Формула Мэчина. Два соседних частичных значения знакопеременного ряда.
    def atan(n):
        lo = sum(Q((-1)**j,(2*j+1)*n**(2*j+1)) for j in range(12))
        return lo,lo+Q(1,25*n**25)
    a,b = atan(5)
    c,d = atan(239)
    return 16*a-4*d,16*b-4*c


PI_LO,PI_HI = pi_interval()


def coefficients(q):
    x = q**3
    v = Q(1)/(3*(1+2*x))
    return 4*(1+x)*v, v, 2*x*v


def minimum(q):
    return q*(2+q**3)/(1+2*q**3)


def nec_cube(q):
    x = q**3
    return 2*(2+x)**3/(27*(1+x)**2)


def asin_series(y,n):
    # asin(√y)/√y, первые n членов. Все коэффициенты положительны и ≤ 1.
    return sum(Q(comb(2*j,j),4**j*(2*j+1))*y**j for j in range(n))


def jensen(q,s):
    u,v,w = coefficients(q)
    def primitive(t):
        return w*t-s*t**3/3+u*t**4/4-v*t**7/7
    prev = total = Q(0)
    for k in range(1,N+1):
        curr = primitive(Q(k,N))
        mean = N*(curr-prev)
        assert mean>0
        total += down(1/mean)
        prev = curr
    return total/N


def cell_bounds(a,b,c,d):
    # Сначала исключены пустые ячейки. Ни одно значение между узлами не пропущено.
    m = minimum(a)
    y = 1-d/m if d<m else Q(0)
    rhs = (PI_HI-2*down(y)*asin_series(y,6))/down(c)
    j = jensen(b,c)
    return j, rhs, down(max(m,c))*(j-rhs)


def cover(a=Q(0),b=Q(1),c=Q(3,4),d=Q(1),level=0):
    bounds = None
    if a>=CORNER_Q and d<=CORNER_S:
        kind = "monotone"
    elif c>=minimum(b) or d**3<nec_cube(b):
        kind = "empty"
    else:
        bounds = cell_bounds(a,b,c,d)
        if bounds[2]<=LIMIT:
            if level>=12:
                raise ArithmeticError("Для ячейки не получена нижняя граница")
            x,y = (a+b)/2,(c+d)/2
            for l,r in ((a,x),(x,b)):
                for low,high in ((c,y),(y,d)):
                    yield from cover(l,r,low,high,level+1)
            return
        kind = "jensen"
    yield (a,b,c,d,level,kind,bounds)


def simpson(s,n):
    # q=1. На [0,1] имеем |Q'|≤2, |Q''|≤11, |Q'''|≤19, |Q''''|≤40.
    def poly(t):
        return (2+8*t**3-t**6)/9-s*t*t
    assert n>0 and n%2==0 and 0<s<1
    assert all(poly(Q(2*j+1,256))-Q(1,128)>Q(1,9) for j in range(128))
    # Оценка четвёртой производной Q^(-1/2) и остатка формулы Симпсона.
    bound = (Q(105,16)*3**9*2**4 + Q(45,4)*3**7*4*11
             + Q(9,4)*3**5*11**2 + 3*3**5*2*19 + Q(1,2)*3**3*40)
    err = bound/(180*n**4)
    total = sum((1 if j in (0,n) else 4 if j%2 else 2)*down(1/poly(Q(j,n)))
                for j in range(n+1))/(3*n)
    return total-err, total+err+Q(1,SCALE)


def critical(n=2048):
    # s*=∛(1/2). Направления округления для интеграла и углового члена независимы.
    lo,hi = Q(".7937005259840997"),Q(".7937005259840998")
    assert lo**3 < Q(1,2) < hi**3
    jlo,jhi = simpson(lo,n)[0],simpson(hi,n)[1]
    y = 1-hi
    rhs_hi = (PI_HI-2*down(y)*asin_series(y,20))/down(hi)
    y = 1-lo
    rhs_lo = (PI_LO-2*up(y)*(asin_series(y,20)+y**20/(1-y)))/up(lo)
    return jlo-rhs_hi,jhi-rhs_lo


def decimal(x,upper=False):
    # В CSV границы округляются только наружу.
    n = -(-x*10**12//1) if upper else x*10**12//1
    return f"{n//10**12}.{n%10**12:012d}"


def records():
    lo,hi = critical()
    assert Q(".03899263") < lo < hi < Q(".03899264") < LIMIT
    for a,b,c,d,level,kind,bounds in cover():
        yield dict(q0=str(a),q1=str(b),s0=str(c),s1=str(d),level=level,method=kind,
                   J_lower=decimal(bounds[0]) if bounds else "",
                   rhs_upper=decimal(bounds[1],True) if bounds else "",
                   gap_lower=decimal(bounds[2]) if bounds else decimal(lo) if kind=="monotone" else "")


if __name__=="__main__":
    rows = list(records())
    save("universal-nec.csv",rows)
    print({k:sum(r["method"]==k for r in rows) for k in ("monotone","empty","jensen")})
    print("Инфимум", *(decimal(x,i) for i,x in enumerate(critical())))
