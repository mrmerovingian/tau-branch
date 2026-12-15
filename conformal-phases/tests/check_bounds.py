"""Independent rational stress checks and negative controls for Sections 2-8.
These finite tests verify intermediate inequalities, not the theorem by sampling.
"""
from fractions import Fraction as F
from itertools import product
from math import isclose, log
import sympy as sp

def spectral():
    # Four distinct normalizations, arbitrary rotations including mixed time-space.
    Q=sp.eye(4)
    for i,j in [(0,1),(2,3),(0,3),(1,2)]:
        R=sp.eye(4)
        R[i,i]=R[j,j]=sp.Rational(3,5)
        R[i,j]=sp.Rational(-4,5)
        R[j,i]=-R[i,j]
        Q=Q*R
    for e in [(1,1,1,1),(7,2,2,5),(3,9,11,11),(10**6,1,100,10)]:
        D=sp.diag(*e)
        E=Q*D.inv()
        g=Q*sp.diag(-1,1,1,1)*D**2*Q.T
        H=sp.zeros(4)
        for i in range(1,4):
            for sign in (-1,1):
                k=E[:,0]+sign*E[:,i]
                assert (k.T*g*k)[0]==0
                H+=k*k.T/2
        assert (g*H).trace()==0 and H==E*sp.diag(3,1,1,1)*E.T
        # Unweighted Euclidean inverse modulus gives the wrong trace.
        assert (g*(E*E.T)).trace()==2
    print("24 null vectors, 4 coercive contractions and 4 negative controls OK")

def chains():
    q=F(7,8)
    assert 1-q < (1+q)/4
    # Every doubled ball fits the annulus [t_i/2, 3 t_i/2].
    assert 3*q**9 < 1 < 3*q**8
    for R in (F(1,8), F(1,2**200), F(1,10**30)):
        for i in range(128):
            t=R*q**i/2
            for center in (t,R-t):
                assert 0<center-t/2 and center+t/2<R
            assert t*(1-q)+t/16 < min(t/4,q*t/4)
    # In dimension n, r^(n-2) and Poincare exactly cancel. Holder duality.
    n=sp.Symbol('n',integer=True,positive=True)
    assert sp.simplify(1+(n-2-n)/sp.Integer(2))==0
    assert sp.cancel(1/(2*n)+(2*n-1)/(2*n)-1)==0
    assert sp.cancel(1/(2*n-1)*((2*n-1)/(2*n))-1/(2*n))==0
    print("768 doubled balls checked, overlap <= 9 per chain, scaling and dual exponents OK")

def weights():
    # Independent integral identities for pure powers, including both endpoints.
    x=sp.Symbol('x',positive=True)
    for n in (4,5,8,20):
        for a in (-1,0,1):
            beta=sp.Rational(2*n-1+a,2*n-1)
            primitive=sp.log(x) if a==0 else x**(1-beta)/(1-beta)
            assert sp.simplify(primitive.diff(x)-x**(-beta))==0
            assert (sp.limit(primitive,x,sp.oo)==sp.oo)==(a<=0)
    # Geodesic zero and integrated cost for h=1/L. Work in log L, never exp(-L).
    for j in range(6,26):
        d=F(1,2**j)
        assert d*(1/d)==1 and d*(2/d)==2
        assert d**8*(2/d)==2*d**7
        assert (d/2)**7/d**7==F(1,128)
        L=256/d
        assert L>2**j and 8*24/(L**4*d)<2**(-j)
        assert log(8)+j*log(2)-float(L)<-j*log(2)
    assert isclose(float(sum(2*F(1,2**(7*j)) for j in range(6,26))),
                   float(2*F(1,2**42)/(1-F(1,128))),rel_tol=1e-14,abs_tol=0)
    print("12 sharp-power controls and 20 implicit geodesic scales OK")

def margins():
    # Dimensionless residuals after dividing by A^2/r^2 and s^2 A/r^2.
    count=0
    for n,L,N,tc,xc in product((4,5,9,32),(2,13,256,2**16),
            (F(1),F(5,4),F(2)),[F(i,5) for i in range(-5,6)],[F(i,5) for i in range(-5,6)]):
        B=tc**2+xc**2
        if B>1: continue
        for m in (F(1,L**2),F(1,L),F(3,2)+F(1,L**2)):
            a=N**-2
            rho=F(1,16*(n-2)*L**2)
            null=8/N*(n-4+2*B+2*m*(1-B))-(tc/N+xc)**2
            null-=8*(n-2)*rho*(tc/N**3+2*xc/N**2)
            wave=n-3-a+m+(1+a)*(2-m)*tc**2+(n-2)*rho*tc*a
            assert null>=F(9,2*L**2) and wave>=F(15,16*L**2)
            count+=1
    # Without the positive lower bound on m the transverse null margin can vanish.
    assert 8*(4-4+0+2*0)==0
    print(count,"radial stress checks and limiting control OK")

if __name__=='__main__':
    if not __debug__: raise RuntimeError('Run without -O')
    spectral()
    chains()
    weights()
    margins()
