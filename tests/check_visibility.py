"""Algebra and exact families. These tests do not prove global statements."""
import csv
from itertools import combinations, combinations_with_replacement, product
from pathlib import Path
import mpmath as mp
import sympy as s

DATA = Path(__file__).resolve().parents[1]/"data"


def space_time():
    def W(a,b,c,d):
        if a == b or c == d:
            return s.S.Zero
        i = pairs.index(tuple(sorted([a,b])))
        j = pairs.index(tuple(sorted([c,d])))
        return var[min(i,j),max(i,j)] * (1 if a<b else -1) * (1 if c<d else -1)
    k,l = 0,1
    I, A = range(4), range(2,4)
    inv = s.Matrix([[0,-1,0,0],[-1,0,0,0],[0,0,1,0],[0,0,0,1]])
    pairs = list(combinations(I,2))
    var = {(i,j):s.Symbol(f"w{i}{j}") for i,j in combinations_with_replacement(range(6),2)}
    components = list(var.values())
    equations = [W(0,1,2,3)+W(1,2,0,3)+W(2,0,1,3)]
    equations += [sum(inv[i,j]*W(i,a,j,b) for i,j in product(I,repeat=2))
                  for a,b in product(I,repeat=2)]
    def kernel():
        return s.linear_eq_to_matrix(equations,components)[0].nullspace()
    assert len(kernel()) == 10
    equations += [W(k,a,k,b) for a in A for b in I]
    equations += [W(2,3,k,b) for b in I] + [W(2,3,2,3)]
    remaining = kernel()
    assert len(remaining) == 4
    for v in remaining:
        sub = dict(zip(components,v))
        assert all(W(k,a,l,b).subs(sub)==0 for a,b in product(A, repeat=2))
        assert W(k,l,k,l).subs(sub) == 0
    # The opposite sheet is used via (P8).
    equations += [W(2,3,l,a) for a in A]
    last = kernel()
    assert len(last) == 2
    sub = dict(zip(components, s.Matrix.hstack(*last)*s.Matrix(s.symbols('p q'))))
    assert all(W(k,a,b,c).subs(sub)==0 for a,b,c in product(I,repeat=3))
    for c,d in pairs:
        F = s.Matrix(4,4,lambda i,j: W(i,j,c,d).subs(sub))
        invariant = (F.T*inv*F*inv).trace().expand()
        P = F*inv*F.T - invariant*inv/4
        assert invariant == 0 and P.row(k)==s.zeros(1,4)
    print("P7-P10: Weyl dimensions 10 -> 4 -> 2; flux identically zero")


def desitter():
    H,c,e = s.symbols('H chi eta', positive=True)
    r = s.sin(c)/(H*s.cos(e))
    for sign in (1,-1):
        theta = H*s.cos(e)*(s.diff(r**2,e)+sign*s.diff(r**2,c))/r**2
        assert s.trigsimp(theta-2*H*(s.sin(e)+sign*s.cos(e)*s.cot(c)))==0
    tally=[0]*3
    with (DATA/"visibility.csv").open() as f:
        for row in list(csv.reader(f))[1:]:
            c,e,left,right,num,p,m,area = map(float,row)
            assert max(m,p) < 1e-12
            assert min(left,right) == 90-e-max(c,180-c) >= 0
            count = int(abs(p)<1e-12)+int(abs(m)<1e-12)
            assert num == count
            assert (abs(area-1)<1e-12) == (num>0)
            tally[count] += 1
    assert sum(tally)==318 and tally[2]==1 and tally[1]==30
    print("V4,V10: zero, one, two light-only endpoints",tally)


def anchor():
    U,V,a,r,k,w,m,L = s.symbols("U V a r k w m L")
    b = 1/a
    T = (U+V)/(a-U)/(b-V)
    slope = s.factor(s.diff(T,U)/s.diff(T,V))
    D = (U+V)/(a-U)/(b+U)
    assert s.factor((s.diff(slope,U)-slope*s.diff(slope,V))/(2*slope)-D)==0
    assert s.factor(V+slope*U-(1-U*V)*D)==0
    F = 1-2*m/r-L*r**2/3
    P = k*k+F*s.diff(F,r,2)/2-s.diff(F,r)**2/4
    assert s.factor(s.diff(P,r)-6*m*F/r**4)==0
    dw = lambda y: s.diff(y,w)-F*s.diff(y,r)/(2*k*w)
    A = -F/(k*k*w)
    mu = dw(A)/2/A
    assert s.factor(mu**2-dw(mu)+P/(4*k*k*w*w))==0
    with (DATA/'visibility-vacuum.csv').open() as f, mp.workdps(48):
        F = lambda z: 1-2/z-z*z/216
        rows=list(csv.reader(f))[1:]
        for i,row in enumerate(rows):
            r,r2,a,b,rb,rc,ri,last,gap=map(mp.mpf,row)
            assert abs(F(rb))+abs(F(rc))<mp.mpf("1e-15")
            assert rb < ri <= r2 < r < rc and abs(a*b-1)<mp.mpf("3e-16")
            assert (gap>0) == (i<40)
            if i % 5 == 0:
                # Integrate 1/F only between the two static radii. No logs of roots.
                k=rc/216-1/rc**2
                diff=mp.quad(lambda z: 1/F(z),[r2,r])
                assert abs(k*diff+2*mp.log(a))<mp.mpf("2e-15")
    print("A3,A6,A9: comparison signs, 41 vacuum triangles, 9 direct quadratures OK")


def closed():
    # L4: verify the principal symbol of the TT operator.
    x = s.Matrix(s.symbols("x0:3"))
    A = s.diag(1,-1,0)
    L = x.dot(x)*s.eye(3)-x*x.T
    TT = L*A*L - L*(L*A).trace()/2
    assert (TT*x).applyfunc(s.expand)==s.zeros(3,1) and s.expand(TT.trace())==0
    assert TT.subs(dict(zip(x,(0,0,1)))) == A
    # L7: reduce B'' to (Delta - 1)B; here B and I are arbitrary symbols.
    t = s.symbols("t",real=True)
    i = -s.pi/6
    a = 1/s.cos(i)
    B = s.Function("B")(t)
    I = s.Function("I")(t)
    U = a**3*I+a*a*s.cos(t)*B
    Delta = a**3*(s.sin(t-i)*B.diff(t)-s.cos(t-i)*B)+a*a*s.cos(t)*(B.diff(t,2)+B)
    E = U.diff(t,2)+2*s.tan(t)*U.diff(t)-Delta
    E = E.subs(I.diff(t,2),(s.sin(t-i)*B).diff(t)).subs(I.diff(t),s.sin(t-i)*B)
    assert s.trigsimp(s.expand_trig(E))==0
    # L9-L12, either sign; compute the full signed energy and output coefficient.
    k,z = s.symbols("k z", positive=True)
    a = s.sqrt(1-k*k)
    for sign in (-1,1):
        X = s.sin(a*z)
        Y = sign*(1-s.cos(a*z))
        assert s.simplify(X.diff(z,2)+sign*a*Y.diff(z))==0
        assert s.simplify(Y.diff(z,2)-sign*a*X.diff(z))==0
        assert s.simplify(X.diff(z)**2+Y.diff(z)**2+k*k)==1
        assert Y.subs(z,0)==Y.diff(z).subs(z,0)==0
        assert s.simplify(s.limit(Y/z**2,z,0)-sign*(1-k*k)/2)==0
    # Independent order of integration. Spheres about the receiver, not the emitter.
    import numpy as np
    nodes, weights = np.polynomial.legendre.leggauss(90)
    D,d = 2*np.pi/3,.02
    h = d/4
    def quad(f,a,b):
        return np.sum(f((a+b)/2+(b-a)*nodes/2)*weights,axis=-1)*np.squeeze(b-a)/2
    def profile(r):
        return np.exp(-1/(1-(r/h)**2))
    norm = quad(lambda r: np.sin(r)**2*profile(r),0,h)
    def from_receiver(alpha):
        def ring(theta):
            low = abs(theta-alpha)[:,None]
            return np.sin(theta)*quad(lambda r:np.sin(r)*profile(r), low,h).reshape(-1)/(2*np.sin(alpha)*norm)
        if D <= alpha-h:
            return 0.
        return quad(ring,alpha-h,min(alpha,D))+(
              quad(ring,alpha,min(alpha+h,D)) if alpha<D else 0.)
    worst = 0.
    with (DATA/'visibility-signal.csv').open() as f:
        rows = list(csv.reader(f))[1:]
    assert len(rows)==241
    for row in rows:
        offset,plus,minus,C,Yp,Ym=map(float,row)
        P = from_receiver(D+(offset-2)*d)
        M = from_receiver(D+(offset+2)*d)
        worst=max(worst,abs(P-plus),abs(M-minus),abs(P-M-C),abs((P-M)**2/4-Yp),abs(Yp+Ym))
    assert worst<2e-10, worst
    print('L4,L7,L9-L14: TT, wave kernel, two geodesics, 241 cap pairs; max error',worst)


if __name__ == "__main__":
    space_time()
    desitter()
    anchor()
    closed()
