"""Rational interval certificate for Lambda=0, r0=A0=1, Kf=200. No floats."""
from math import isqrt
from fractions import Fraction as F

if not __debug__:
    raise RuntimeError("Do not use -O for this certificate")

S = 10**48


def lower(x):
    return F((x*S)//1, S)


def upper(x):
    return -lower(-x)


class I:
    def __init__(self, a, b=None):
        self.l, self.u = lower(F(a)), upper(F(a if b is None else b))
        assert self.l <= self.u

    def __add__(self, x):
        x = interval(x)
        return I(self.l+x.l, self.u+x.u)

    __radd__ = __add__

    def __neg__(self):
        return I(-self.u, -self.l)

    def __sub__(self, x):
        return self + (-interval(x))

    def __mul__(self, x):
        x = interval(x)
        vals = (self.l*x.l, self.l*x.u, self.u*x.l, self.u*x.u)
        return I(min(vals), max(vals))

    __rmul__ = __mul__

    def __truediv__(self, x):
        x = interval(x)
        assert x.l > 0
        return self * I(1/x.u, 1/x.l)

    def sqrt(self):
        def floor_root(x):
            return isqrt(int(x*S*S))
        return I(F(floor_root(self.l),S), F(floor_root(self.u)+1,S))

    def local_log(self):
        assert 1 <= self.l <= self.u <= 2
        z = (self-1)/(self+1)
        power = z
        total = I(0)
        for j in range(52):
            total += 2*power/(2*j+1)
            power = power*z*z
        return total+I(0,3*power.u/105)  # 2/(1-z^2) <= 9/4

    def log(self):
        def at(x):
            assert x > 0
            k = 0
            while x >= 2:
                x /= 2
                k += 1
            while x < 1:
                x *= 2
                k -= 1
            return I(x).local_log()+k*LOG2
        return I(at(self.l).l, at(self.u).u)

    def inside(self, lo, hi):
        assert F(lo) < self.l <= self.u < F(hi), (self.l,self.u)


def interval(x):
    return x if isinstance(x,I) else I(x)


LOG2 = I(2).local_log()


def solve(y):
    p = (6+6*y).sqrt()
    c = -p/3
    d = (c*c+2).sqrt()
    b = (c*c+4).sqrt()-c
    length = (((b+c-d)*(p+c+d))/((b+c+d)*(p+c-d))).log()/d
    time = (p/b).log()-y.log()/2+c*length/2
    residual = 2*time+(1+I(1)/y).log()-I(200).log()
    return residual, b, time, length


if __name__ == '__main__':
    left, right = '0.02523148994227003985', '0.02523148994227003986'
    assert solve(I(left))[0].l > 0 > solve(I(right))[0].u
    _, b, t, length = solve(I(left,right))
    b.inside('2.99086982584247','2.99086982584249')
    t.inside('0.79686823596400','0.79686823596403')
    length.inside('2.07016669186380','2.07016669186383')
    print('Opposite signs certified. 2.07016669186380 < L < 2.07016669186383')
