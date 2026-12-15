"""R2 one-ray certificates. Python >=3.10, standard library, no network.
Run without flags to compare the stored CSV. --write exports a new table.
"""
from dataclasses import dataclass
from functools import lru_cache
from hashlib import sha256
from math import isqrt
from pathlib import Path
import csv
import io
import sys

HERE = Path(__file__).resolve().parent
PLAN = "0f029d9d865e6a57ef00b238c8d951dc5e2b8777d3fc1950c1d1f953d33b0da5"
S = 1 << 256


def check(ok, message):
    if not ok:
        raise ValueError(message)


def up(a, b):
    return -(-a // b)


@dataclass(frozen=True)
class Box:
    """Endpoints in units of 2^-256. All quotients round outwards."""
    lo: int
    hi: int

    def __post_init__(self):
        check(self.lo <= self.hi, 'empty interval')

    def __add__(self, other):
        y = box(other)
        return Box(self.lo + y.lo, self.hi + y.hi)

    __radd__ = __add__

    def __neg__(self):
        return Box(-self.hi, -self.lo)

    def __sub__(self, other):
        return self + (-box(other))

    def __rsub__(self, other):
        return box(other) + (-self)

    def __mul__(self, other):
        y = box(other)
        p = (self.lo*y.lo, self.lo*y.hi, self.hi*y.lo, self.hi*y.hi)
        return Box(min(p)//S, up(max(p), S))

    __rmul__ = __mul__

    def __truediv__(self, other):
        y = box(other)
        check(y.lo > 0, 'denominator not certified positive')
        return self * Box(S*S//y.hi, up(S*S, y.lo))

    def __pow__(self, n):
        check(type(n) is int and n >= 0, 'invalid exponent')
        result = box(1)
        for _ in range(n):
            result = result * self
        return result

    def root(self):
        check(self.lo >= 0, 'sqrt crosses zero')
        return Box(isqrt(self.lo*S), isqrt(self.hi*S)+1)

    def decimals(self):
        # Absolute accuracy, with room for the smallest deficit (~2^-52).
        def fmt(n):
            i, f = divmod(abs(n), 10**30)
            return ('-' if n < 0 else '') + str(i) + '.' + str(f).zfill(30)
        return fmt(self.lo*10**30//S), fmt(up(self.hi*10**30, S))


def box(x):
    if isinstance(x, Box):
        return x
    check(type(x) is int, 'non-integral scalar')
    return Box(x*S, x*S)


ONE, ZERO = box(1), box(0)


@lru_cache(maxsize=2048)
def trig(t):
    check(0 <= t.lo <= t.hi <= S, 'trigonometric domain')
    y = -t*t
    c, s, dc, ds = ONE, t, ONE, t
    for k in range(1, 37):
        dc = dc*y/((2*k-1)*(2*k))
        ds = ds*y/((2*k)*(2*k+1))
        before_c, before_s = c, s
        c, s = c+dc, s+ds
    # Adjacent odd/even partial sums bracket cosine and sine.
    return Box(before_c.lo, c.hi), Box(before_s.lo, s.hi)


def advance(state, length, omega):
    """Propagate (y,y',integral of y²) for constant a=omega²."""
    y, p, area = state
    h = length
    check(y.lo > 0 and h.lo >= 0, 'invalid initial radius or step')
    if omega is None:
        end, slope = y+h*p, p
        increment = h*(y*y+y*end+end*end)/3
    else:
        c, s = trig(omega*h)
        u = p/omega
        end, slope = y*c+u*s, p*c-omega*y*s
        increment = (y*y+u*u)*h/2 + ((y*y-u*u)*s*c/2 + y*u*s*s)/omega
    # A linear segment or a sine interpolant of phase < pi is positive throughout.
    check(end.lo > 0, 'uncertain endpoint positivity')
    return end, slope, area+increment


def parameters(label, x, omega):
    d, A = 1-x, omega*omega

    def q(t):
        c, s = trig(omega*t)
        return d*c-(1-d*t)*omega*s

    end = q(ONE)
    if label == 'transition':
        check(end.lo <= 0 <= end.hi, 'analytic transition')
        delta = ONE
    elif end.lo > 0:
        delta = ONE
    else:
        check(end.hi < 0, 'unresolved regime')
        lo, hi = 0, S
        for _ in range(144):
            mid = (lo+hi)//2
            test = q(Box(mid, mid))
            if test.lo > 0:
                lo = mid
            elif test.hi < 0:
                hi = mid
            else:
                raise ValueError('unresolved switch sign')
        delta = Box(lo, hi)
    first = advance((ONE, ZERO, ZERO), delta, omega)
    m, slope, I = advance(first, 1-delta, None)
    if delta == ONE:
        p, coeff = 3, m*m/(3*A*A)
    else:
        p, coeff = 2, (I-first[2])/(2*A)
    return delta, m, slope, I, p, coeff


def trial(x, omega, params, n):
    delta, m, slope, I, power, coeff = params
    eps, A = ONE/(1 << n), omega*omega
    v = eps**4
    first = advance((ONE, v, ZERO), delta-eps, omega)
    middle = advance(first, eps, None)

    def finish(length):
        state = advance(middle, length, omega) if length != ZERO else middle
        y, p, area = advance(state, 1-delta-length, None)
        return m*p-slope*y, x*p+(1-x)*y, area

    length, steps, bad = ZERO, 0, None
    if power == 2:
        lo, hi = eps/2, 2*eps
        check((finish(lo)[0]-v).lo > 0, 'lower bracket')
        bad_w, bad, _ = finish(hi)
        check(bad_w.hi < 0 and bad.hi < 0, 'past violation missed')
        for steps in range(1, 101):
            length = (lo+hi)/2
            W = finish(length)[0]
            if (W-v/2).lo > 0 and (W-3*v/2).hi < 0:
                break
            if (W-v).lo > 0:
                lo = length
            elif (W-v).hi < 0:
                hi = length
            else:
                raise ValueError('unresolved balance')
        else:
            raise ValueError('balance iteration limit')
    W, q, area = finish(length)
    check(q.lo > 0 and W.lo > 0, 'past sign')
    E = A*(eps+length)
    b2 = ONE/(area+v)
    b = b2.root()
    D = area+v-I
    J = b2*area
    k = (1-J)/2
    gap = (ONE/I).root()-b
    check(min(b.lo, (v*b).lo, k.lo, gap.lo, D.lo) > 0, 'uncertain strict sign')
    L, R, t = A*eps, A*length, 1-delta
    lower = m*m*v*(2*delta-delta**2) + m**4*(t*(L*L+R*R)/A+(L**3-R**3)/(3*A*A))
    check((D-v-lower).lo > 0, 'finite lower bound')
    ratio = D/(coeff*(E**power))
    values = dict(x=x, G=2*A, delta=delta, eps=eps, ell=length, v=v, W1=W, Q1=q,
                  rejected_Q1=bad, I=I, b=b, gap=gap, J=J, K0=k, E=E, D=D,
                  lower_with_slack=v+lower, D_over_E2=D/(E**2), c=coeff, ratio=ratio)
    row = dict(n=n, power=power, iterations=steps)
    for key, val in values.items():
        row[key+'_lo'], row[key+'_hi'] = val.decimals() if val is not None else ('','')
    return row, ratio


def run():
    check(sha256((HERE/'protocol.md').read_bytes()).hexdigest()==PLAN, 'plan digest')
    c, s = trig(ONE)
    cases = [('half', ONE/2, ONE), ('early', 9*ONE/10, ONE),
             ('late', 2*ONE/5, ONE), ('transition', c/(c+s), ONE),
             ('endpoint', ONE/5, ONE), ('weak', ONE/2, ONE/2)]
    rows, failures = [], []
    for label, x, omega in cases:
        params = parameters(label, x, omega)
        for n in range(6, 17):
            try:
                row, ratio = trial(x, omega, params, n)
                rows.append(dict(case=label, **row))
                if n == 16:
                    print(label, row['power'], *ratio.decimals())
                    if (100*ratio-99).lo <= 0 or (101-100*ratio).lo <= 0:
                        failures.append((label,n,'ratio outside diagnostic interval'))
            except ValueError as err:
                failures.append((label,n,str(err)))
    check(not failures, str(failures))
    check(len(rows)==66, 'missing rows')
    stream = io.StringIO()
    writer = csv.DictWriter(stream, fieldnames=rows[0], lineterminator='\n')
    writer.writeheader()
    writer.writerows(rows)
    result = stream.getvalue().encode()
    dest = HERE/'certificates.csv'
    if sys.argv[1:]==['--write']:
        dest.write_bytes(result)
    else:
        check(sys.argv[1:]==[], 'usage: python3 check.py [--write]')
        check(result==dest.read_bytes(), 'stored CSV mismatch')
    print(len(rows), 'certificates,',sum(bool(row['rejected_Q1_hi']) for row in rows),
          'negative controls, CSV SHA-256',sha256(result).hexdigest())


if __name__ == '__main__':
    run()
