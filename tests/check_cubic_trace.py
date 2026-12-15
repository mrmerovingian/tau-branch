"""Enclose the trace residuals by rational arithmetic. Then verify the two CSV files."""
import csv
from fractions import Fraction as F
from itertools import permutations
from math import fsum, isclose
from pathlib import Path
import sys

import check_focusing as ode

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/'analysis'))
import cubic_trace


class I:
    """Closed interval with exact rational endpoints."""
    def __init__(self, lo, hi=None):
        self.lo = F(lo)
        self.hi = self.lo if hi is None else F(hi)
        assert self.lo <= self.hi

    def __add__(self, x):
        x = interval(x)
        return I(self.lo+x.lo, self.hi+x.hi)

    __radd__ = __add__

    def __neg__(self):
        return I(-self.hi, -self.lo)

    def __sub__(self, x):
        return self + (-x)

    def __rsub__(self, x):
        return x + (-self)

    def __mul__(self, x):
        x = interval(x)
        candidates = [a*b for a in (self.lo,self.hi) for b in (x.lo,x.hi)]
        return I(min(candidates),max(candidates))

    __rmul__ = __mul__

    def __pow__(self, n):
        assert isinstance(n,int) and n >= 0
        vals = [self.lo**n, self.hi**n]
        if self.lo <= 0 <= self.hi:
            vals.append(F(0)**n)
        return I(min(vals),max(vals))

    def __abs__(self):
        return I(0 if self.lo<=0<=self.hi else min(abs(self.lo),abs(self.hi)),
                 max(abs(self.lo),abs(self.hi)))

    def rounded(self):
        q = 10**10
        return I(F((self.lo*q)//1,q),F(-((-self.hi*q)//1),q))


def interval(x):
    return x if isinstance(x,I) else I(x)


POINTS = {
    'conformal': (-130, -43, 245, 258),
    'kinetic': (-130, -123, 245, 258, 465),
    'K': (-135, -45, -44, 246, 266),
}


def invariants(j, state):
    lo,hi,u,v,p,q = state[:6]
    C, r, B = I(p,q), I(lo,hi), I(u,v)
    if j < 0:
        B = -B
    else:
        C = -C
    H = B-C*r
    # Recover derivatives in the increasing time direction from C/C_amplitude.
    if j < -120:
        t, scale = F(j+140,20), F(50)
    elif j < 0:
        t, scale = F(-40-j,20), F(-50)
    elif j < 270:
        t, scale = F(j-230,40), F(25)
    else:
        assert 270 <= j <= 520
        t = None
    c1 = c2 = c3 = I(0)
    if t is not None:
        assert 0 < t < 1
        amp = F('1.1') if j < 0 else F('-3.5')
        z = C*(1/amp)
        # S' = S(1-S) P. Differentiate this equation twice.
        P = scale*(t**-2 + (1-t)**-2)
        dP = 2*scale**2*((1-t)**-3 - t**-3)
        ddP = 6*scale**3*((1-t)**-4 + t**-4)
        v1 = z*(1-z)*P
        v2 = v1*(1-2*z)*P + z*(1-z)*dP
        v3 = (v2*(1-2*z)-2*v1*v1)*P + 2*v1*(1-2*z)*dP + z*(1-z)*ddP
        c1,c2,c3 = amp*v1,amp*v2,amp*v3
    # Independent computation via dH/deta=r (1-C'-C²-.01r⁴) and its derivatives.
    f = 1-c1-C**2-F('.01')*r**4
    h1 = r*f
    df = -c2-2*C*c1+F('.04')*r**3*H
    ddf = -c3-2*(c1**2+C*c2)+F('.04')*(r**3*h1-3*r**2*H**2)
    h2 = r*df-H*f
    h3 = r*ddf-2*H*df-h1*f
    R = 6*(r*h1+2*H**2+r**2)
    dR = 6*(r*h2+3*H*h1-2*r*H)
    ddR = 6*(r*h3+2*H*h2+3*h1**2+2*H**2-2*r*h1)
    E = 24*(H**2+r**2)*(H**2+r*h1)
    X = -r**2*ddR-2*r*H*dR
    TK = 4*(-2*r*h1-3*H**2-r**2)-(-2*r*h1+2*r**2+6*C*r*H)
    return dict(R=R, E4=E, boxR=X, r6=r**6, TK=TK, cubic=-6*C*r*H)


def determinant(M):
    n = len(M)
    total = I(0)
    for perm in permutations(range(n)):
        inv = sum(x>y for k,x in enumerate(perm) for y in perm[k+1:])
        term = I((-1)**inv)
        for i,j in enumerate(perm):
            term *= M[i][j]
        total += term
    return total


def certify():
    previous_step_count = ode.N
    try:
        ode.N = 160000
        states = ode.arm(True) | ode.arm(False)
    finally:
        ode.N = previous_step_count
    cells = {t:invariants(t,states[t]) for t in set().union(*POINTS.values())}
    limits = {}
    for mode,nodes in POINTS.items():
        extra = [] if mode=='conformal' else ['r6' if mode=='kinetic' else 'TK']
        cols = ['E4','boxR'] + extra
        M = [[I(1)]+[cells[i][c].rounded() for c in cols] for i in nodes]
        w = [(-1)**i * determinant(M[:i]+M[i+1:]) for i in range(len(nodes))]
        assert all(abs(x).lo > 0 for x in w)
        # In the last mode the target can be changed from R to R+TK:
        # TK is a fit column. This avoids interval widening in the difference.
        y = 'cubic' if mode=='K' else 'R'
        top = abs(sum(x*cells[t][y].rounded() for x,t in zip(w,nodes)))
        bot = sum(abs(x) for x in w)
        low,high = top.lo/bot.hi, top.hi/bot.lo
        expected = {'conformal':('480.1420','480.2965'),
                    'kinetic':('406.1217','406.5344'), 'K':('32.5409','32.5831')}
        a,b = map(F, expected[mode])
        assert a < low <= high < b
        print(mode,'rational bounds',float(low),float(high))
        limits[mode]=(low,high)
    return cells,limits


def numerical(cells, limits):
    def load(name):
        with (ROOT/'data'/name).open() as f:
            return [{k:v if k=='mode' else float(v) for k,v in row.items()}
                    for row in csv.DictReader(f)]
    table, dual = load('cubic-trace.csv'), load('cubic-trace-certificate.csv')
    assert len(table)==700 and len(dual)==14
    for k,row in enumerate(table):
        assert row['eta']==(k-199)/1000
    for left,right in zip((table,dual),cubic_trace.solve(80000)):
        assert len(left)==len(right)
        for a,b in zip(left,right):
            assert set(a)==set(b)
            for key in a:
                if key=='mode':
                    assert a[key]==b[key]
                else:
                    assert isclose(a[key],b[key],rel_tol=1.e-9,abs_tol=1.e-8), (key,a,b)
    for mode,points in POINTS.items():
        part = [x for x in dual if x['mode']==mode]
        assert [round(x['eta']*1000) for x in part]==list(points)
        add = [] if mode=='conformal' else ['r6' if mode=='kinetic' else 'TK']
        for row,t in zip(part,points):
            for c in ('R','E4','boxR','r6','TK'):
                assert row[c]==table[199+t][c]
                a = cells[t][c]
                assert float(a.lo)-1.e-8 <= row[c] <= float(a.hi)+1.e-8
            target = (row['R']+row['constant']+row['euler']*row['E4']
                      +row['box']*row['boxR']+row['extra']*sum(row[c] for c in add))
            assert abs(target-row['residual']) < 1.e-8
            assert abs(abs(target)-row['floor']) < 1.e-8
            assert row['floor']==part[0]['floor'] and row['weight']*target>0
            assert limits[mode][0] < row['floor'] < limits[mode][1]
        assert abs(fsum(abs(x['weight']) for x in part)-1)<1.e-11
        assert abs(fsum(x['weight'] for x in part))<1.e-11
        for c in ['boxR','E4']+add:
            assert abs(fsum(x['weight']*x[c] for x in part)) < 1.e-10*max(abs(x[c]) for x in part)
        val = fsum(x['weight']*x['R'] for x in part)
        assert abs(val-part[0]['floor'])<1.e-8
    print('700 samples, 14 witnesses, 3 minimax equalities verified')


if __name__=='__main__':
    numerical(*certify())
