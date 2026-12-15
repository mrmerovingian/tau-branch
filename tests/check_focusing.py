"""Directed rational enclosures, then independent checks against the ray tables."""
import csv
from fractions import Fraction as F
from math import cos, factorial, log, sin
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'analysis'))
import focusing

Q = 10**15                 # fixed-point scale. No floating-point operations in certify()
N = 40000                  # cells per unit conformal time


def ceil(x, d):
    return -(-x // d)


def gate(j, m):
    """Enclose S(j/m) via e^(-x) = (e^(-x/64))^64, x >= 0."""
    if j <= 0:
        return 0, 0
    if j >= m:
        return Q, Q
    num, den = m * abs(m-2*j), j*(m-j)
    if num >= 64 * den:
        lo, hi = 0, 1  # e^-64 < 2^-64 < 1/Q
    else:
        # Alternating Taylor polynomials of orders 7 and 8 at 0 <= x/64 < 1.
        # Horner evaluation of 1-z*(1-z/2*(1-z/3*...)).
        lo, hi = Q, Q
        for k in range(8, 0, -1):
            lo, hi = Q-ceil(num*hi, 64*k*den), Q-num*lo//(64*k*den)
        lo = max(0, lo-ceil(Q * num**8, (64*den)**8 * factorial(8)))
        for _ in range(6):
            lo, hi = lo*lo//Q, ceil(hi*hi,Q)
    left, right = Q*Q//(Q+hi), ceil(Q*Q,Q+lo)
    return (left, right) if 2*j >= m else (Q-right, Q-left)


def profile(j, past):
    # |C| along one arm, s=|eta|. All knots coincide with cell boundaries.
    if past:
        lo, hi = gate(min(j-4*N//100, 14*N//100-j), 2*N//100)
        return 11*lo//10, ceil(11*hi,10)
    lo, hi = gate(min(j-23*N//100, 56*N//100-j), 4*N//100)
    return 7*lo//2, ceil(7*hi,2)


def arm(past):
    """Rational enclosure of r, |B| and the integral of r²p²+2rp|B|−r⁶/100."""
    r, R, u, U = Q, Q, 0, 0
    s, S = 0, 0
    records = {}
    end = N//5 if past else 3*N//5
    x, y = profile(0, past)
    for j in range(end+1):
        if j % (N//1000) == 0:
            key = (-1 if past else 1)*j*1000//N
            z = tuple(F(v,Q) for v in (r,R,u,U,x,y))
            records[key] = (*z, F(s, N*Q), F(S, N*Q))
        if j == end:
            break
        a, b = profile(j+1, past)
        p, P = min(x,a), max(y,b)
        x, y = a, b
        # Throughout the cell r is decreasing, |B| increasing. Bootstrap until
        # the first r=0. Positive w below excludes such a first zero.
        V = ceil((N*U+R)*Q, N*Q-P)
        w = r - ceil(P*R + V*Q, N*Q)
        assert 0 < w <= r <= R <= Q and 0 <= u <= U <= V
        # For a lower (upper) sum use cell extrema, not endpoints only.
        s += (w*w*p*p+2*w*p*u*Q)//Q**3 - ceil(R**6,100*Q**5)
        S += ceil(R*R*P*P+2*R*P*V*Q,Q**3) - w**6//(100*Q**5)
        # (1−r⁴/100)r is increasing on [0,1].
        r, R, u, U = (
            w, R - (p*w+u*Q)//(N*Q),
            u+(w*Q + p*u - ceil(w**5,100*Q**3))//(N*Q),
            U+ceil(R*Q + P*V - R**5//(100*Q**3),N*Q)
        )
    return records


def cot_interval(x):
    assert 0 < x < F('1.2')
    def t(k, n):
        return sum((-1)**j*x**(2*j+k)/factorial(2*j+k) for j in range(n))
    return t(0,8)/t(1,9), t(0,9)/t(1,8)


def certify():
    data = arm(True) | arm(False)
    def bound(t):
        r, R, _, _, p, P, s, S = data[t]
        return 2*(r*r*p+s), 2*(R*R*P+S)
    for a,b,lo,hi in [(-60,270,'8.22202','8.22430'), (-58,264,'8.32375','8.32592'),
                      (-100,450,'6.25824','6.26281'), (-200,600,'3.74976','3.75384')]:
        low = bound(a)[0] + bound(b)[0]
        high = bound(a)[1] + bound(b)[1]
        print('certified interval',a,b,float(low),float(high))
        assert F(lo) < low <= high < F(hi)
    # Worst phase on both shells for −2 p_i + 2 p_f, p=kR/R.
    r,R,u,U,*_ = data[-200]
    pi = -R*(U + R*cot_interval(F('1.18')-F(1,512))[1])
    r,R,u,U,*_ = data[600]
    pf = R*(U - r*cot_interval(F('1.18')+F(2,512)-F('.8'))[0])
    assert -F('.51') < pi and 0 < pf < F('.10')
    assert F('3.74')+2*pi-2*pf > F('2.52')
    ell = F(1,512)
    v = F('1.18')-3*ell/32
    xi_lo = v-F('.854')-F('.2')+ell
    xi_hi = v-F('.717')-F('.2')+ell
    assert 0 < xi_lo < xi_hi < F('.27') and F('1.18')+2*ell+F('.002')*F('1.054') < F('1.19')
    assert cot_interval(xi_lo)[1]*4*ell < F(1,4)
    assert 29*ell/32 < F('.002') and F('1.002')*ell < xi_lo
    return data


def samples(name):
    with (ROOT / 'data' / (name+'.csv')).open() as f:
        return [list(map(float,row.values())) for row in csv.DictReader(f)]


def numerical(data):
    rows = samples('affine-focusing')
    old = samples('writer-ray')
    assert len(rows) == 974
    fine = focusing.solve(128000)
    assert len(rows) == len(fine)
    errors = [max(abs(row[j]-new[j]) for row,new in zip(rows,fine)) for j in range(13)]
    print('step doubling, max absolute differences per column',errors)
    assert max(errors[:4]+errors[5:8]+errors[9:]) < 1.e-8
    assert errors[4] < 1.e-7 and errors[8] < 1.e-6
    for j, row in enumerate(rows):
        t,r,H,xi,R,m,plus,p,lam,Tkk,cost,negative,positive = row
        assert abs(xi+t+.20-(1.18-3/(32*512))) < 1.e-12
        assert abs(R*r-sin(xi)) < 1.e-11 and abs(m-p*R) < 1.e-11
        assert abs(m-H*sin(xi)+r*cos(xi)) < 1.e-11
        assert abs(plus-H*sin(xi)-r*cos(xi)) < 1.e-11
        assert abs(negative-positive-cost) < 1.e-10
        if j:
            assert lam > rows[j-1][8]
            assert negative >= rows[j-1][11] and positive >= rows[j-1][12]
        if j+1 < len(rows):
            ot,orr,oh,ox = old[j][:4]
            assert max(abs(t-ot),abs(orr-r),abs(oh-H),abs(xi-ox-1/(32*512))) < 1.e-10
        if j-200 in data:
            low,high = data[j-200][:2]
            assert float(low)-1.e-11 <= r <= float(high)+1.e-11
    assert rows[100][5] < rows[100][6] < 0 < rows[650][5] < rows[650][6]
    assert abs(rows[-1][0]+1/512-old[-1][0]-1/4096) < 1.e-11
    assert abs(rows[-1][3]-(1.18-old[-1][0]-1/4096-.2+29/(32*512))) < 1.e-11
    # No C or dC in this second computation. Simpson rule on the geometric term.
    for i,j in [(140,470), (142,464), (100,650), (0,800)]:
        x,y = rows[i],rows[j]
        geom = 2*(y[7]-x[7])
        poly = geom + 2*log(y[4]/x[4])**2/(y[8]-x[8])
        geom += sum((1 if k in (i,j) else 2+2*((k-i)%2)) *
                    2*(rows[k][7]/rows[k][1])**2 for k in range(i,j+1))/3000
        exact = y[10]-x[10]
        assert poly < exact and abs(geom-exact) < 7.e-7
        print('Raychaudhuri',x[0],y[0],poly,geom,exact)


if __name__ == '__main__':
    numerical(certify())
