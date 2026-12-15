"""Outward bounds at the change of type and independent checks of both tables."""
from csv import DictReader
from decimal import Decimal as Dec, localcontext
from fractions import Fraction as F
from math import isclose, isqrt, pi
from pathlib import Path
import sys

from check_focusing import arm, gate, Q

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/'analysis'))
import parent


class I:
    """Rational intervals. Only square root needs directed truncation."""
    def __init__(self, lo, hi=None):
        self.lo, self.hi = F(lo), F(lo if hi is None else hi)
        assert self.lo <= self.hi

    def __neg__(self):
        return I(-self.hi,-self.lo)

    def __add__(self, other):
        o = enclose(other)
        return I(self.lo+o.lo,self.hi+o.hi)

    __radd__ = __add__

    def __sub__(self, other):
        return self+(-other)

    def __rsub__(self, other):
        return -self+other

    def __mul__(self, other):
        o = enclose(other)
        values = [a*b for a in (self.lo,self.hi) for b in (o.lo,o.hi)]
        return I(min(values),max(values))

    __rmul__ = __mul__

    def __truediv__(self, other):
        return self * enclose(other).reciprocal()

    def __rtruediv__(self, other):
        return self.reciprocal() * other

    def reciprocal(self):
        assert self.lo*self.hi>0
        return I(1/self.hi,1/self.lo)

    def sqrt(self):
        assert self.lo>0
        den = 10**35
        def lower(v):
            return isqrt(v.numerator*den**2//v.denominator)
        return I(F(lower(self.lo),den),F(lower(self.hi)+1,den))


def enclose(x):
    return x if isinstance(x,I) else I(x)


class Jet:
    """First-order interval derivative along cosmic time."""
    def __init__(self,x,d=0):
        self.x,self.d = enclose(x),enclose(d)

    def __neg__(self):
        return Jet(-self.x,-self.d)

    def __add__(self, other):
        o = other if isinstance(other,Jet) else Jet(other)
        return Jet(self.x+o.x,self.d+o.d)

    __radd__ = __add__

    def __sub__(self, other):
        return self+(-other)

    def __rsub__(self, other):
        return -self+other

    def __mul__(self, other):
        o = other if isinstance(other,Jet) else Jet(other)
        return Jet(self.x*o.x,self.d*o.x+self.x*o.d)

    __rmul__ = __mul__

    def __truediv__(self, other):
        assert isinstance(other,int)
        return self*F(1,other)


def symbol(r,B,b,z):
    """On the plateau, evaluate D, N before acceleration and D*N."""
    g = 7*r
    h = B+g/2
    N = r*r*r*r*r*r/50
    D = 101*N/100
    db = r*r+B*g/2-N/2
    p = D-6*B*g
    P = 3*(D-N)/2-4*B*g+4*g*g
    dp = -9*h*(D-N)-4*g*db-(8*g-4*B)*h*g
    n = D-N-4*B*g+2*g*g
    d = D+2*P*b+18*g*g*b*b+6*g*z
    n0 = N+n*b+6*g*g*b*b
    t1 = -(3*B+2*g)*D+3*N*(g-B)
    t2 = dp+g*(P+2*p)+18*B*g*g
    t3 = -12*B*g*g+2*P*g
    t4 = 12*g*g*g
    f = -b*(t1+b*(t2+b*(t3+b*t4)))-3*z*(n0+2*g*z)
    return d,n0+4*g*z,d*(n0+4*g*z)+2*g*f


def section(r,B,dv):
    g = 7*r
    h = B+g/2
    N = r*r*r*r*r*r/50
    D = 101*N/100
    p = D-6*B*g
    P = 3*(D-N)/2-4*B*g+4*g*g
    v = 1+dv
    b = dv*(1+dv/2)
    delta = b*(p+b*(P+6*g*g*b))/3
    theta = (B*B+delta).sqrt()
    z = (2*b*B*B+v*v*delta)/(v*theta+B)
    d,nb,product = symbol(r,B,b,z)
    # At a root of N we know dot v directly, before interval evaluation.
    acc = -nb/(2*g)
    drift = b*(D-N-4*B*g+2*g*g+6*g*g*b)+3*g*z
    zd = ((B+z)/v-v*v*v*g)*acc-v/2*(v*v*drift+2*b*(N-g*B))
    dr = -h*r*v
    dB = v*(r*r+B*g/2-N/2)
    slope = symbol(Jet(r,dr),Jet(B,dB),Jet(b,v*acc),Jet(z,zd))[2].d
    return d,product,slope


def certificate(table):
    r0,r1,b0,b1,*_ = table[520]
    r,B = I(r0,r1),I(b0,b1)
    lo,hi = F('-4e-7'),F('-3.5e-7')
    assert section(r,B,I(lo))[1].hi < 0
    assert section(r,B,I(hi))[1].lo > 0
    slopes,kinetics = [],[]
    for j in range(20):
        x = I(lo+(hi-lo)*j/20,lo+(hi-lo)*(j+1)/20)
        d,prod,slope = section(r,B,x)
        kinetics.append(d.lo)
        if prod.lo <= 0 <= prod.hi:
            slopes.append(slope.hi)
    print('N=0: D >',float(min(kinetics)),', (DN)dot <',float(max(slopes)))
    assert min(kinetics)>F('6e-6') and max(slopes)<F('-3e-10')
    # At eta=.540 change the velocity of a different, homogeneous, free field.
    r0,r1,b0,b1,*_ = table[540]
    r,B = I(r0,r1),I(b0,b1)
    N = r*r*r*r*r*r/50
    D = 101*N/100
    g = 7*r/2
    for u,sign in [(F('2.9e-7'),-1),(F('3.3e-7'),1)]:
        j = u*u/(6*((B*B+u*u/6).sqrt()+B))
        # Dnew (Nnew-Dnew), after cancelling the static D^2 terms.
        excess = -D*N/100-8*g*j*(D+3*g*j)+2*g*g*u*u
        assert (sign*excess).lo > 0
    # For fixed r and phi the change in D across the fold uses only g_phi.
    dg = -2*r*r*175-7*r*(B+g/2)/2
    P = 3*(D-N)/2+dg-3*B*g+9*g*g/2
    for dv,sign in [(F('9e-8'),1),(F('9.6e-8'),-1)]:
        v = 1+dv
        b = dv*(1+dv/2)
        a = b*((D-6*B*g)+b*(P+6*g*g*b))/3
        z = (2*b*B*B+v*v*a)/(v*(B*B+a).sqrt()+B)
        assert (sign*(D+2*P*b+18*g*g*b*b+6*g*z)).lo > 0


def window_bounds(table):
    r,R,u,U,*_ = table[600]
    assert F('1.014')**2 < u*u+r*r-R**6/300
    assert U*U+R*R-r**6/300 < F('1.015')**2
    h,L,Hmax = F(1,512),F('.999'),F('1.015')
    denom = F('1.414')/(16*F(355,113)*F('.02')*h**6*Hmax**2)
    for j,smooth,chosen in [(17,4180000000,6750000000),(14,6100000000,9900000000)]:
        area = F((j+1)**3-j**3,3*16**3)
        assert 4*denom/area**2 > smooth**2
        y = F(7,32) if j==14 else F(25,32)
        s = (j+F(7,32))/16
        a,b = gate(y.numerator,y.denominator)
        w = I(F(a,Q),F(b,Q))
        p = 1/y**2+1/(1-y)**2
        d1 = w*(1-w)*p*(16 if j==14 else -16)
        d2 = 256*w*(1-w)*((1-2*w)*p*p-2/y**3+2/(1-y)**3)
        signed = (1 if j==14 else -1)*(d2-2*I(L/s,1/(L*s))*d1)
        assert denom*signed.lo/s**4 > chosen**2
        print('Local ML floor, j=',j,'smooth',smooth,'chosen',chosen)
    # Upper envelope for both contact blocks, then the separate cubic vertex.
    e = F('2.71')
    assert 4*(256/e**2+27/e)<180
    s = F(14,16)
    contact = (256*180+32*8/(L*s))/(F('.02')*h**6*L**4*F('1.014')**2*s**4)
    assert F('1.59')*contact/(16*F('3.14')) < F('4.7e10')**2
    assert r>F('.176')
    assert 49*(4/h)**6/(F('.02')**3*F('.176')**10)<F('1.26e17')**2
    lo,hi = table[520][:2]
    assert F('2.15e14')**2 < 49/(h**6*F('.0202')**3*hi**10)
    assert 49/(h**6*F('.0202')**3*lo**10)<F('2.18e14')**2


def raw(r,B,dv):
    """Different evaluation from the original stress tensor and conservation."""
    g = 7*r
    h = B+g/2
    N = r**6/50
    D = 101*N/100
    dg = -h*g
    dh = r*r-N/2-g*g/4
    ddh = -2*h*r*r+3*h*N-g*dg/2
    ddg = (h*h-dh)*g
    k0 = -2*dh-3*h*h-r*r
    k1 = -2*dh+2*r*r-3*h*g
    k2 = D-k1+dg-6*h*g-3*g*g/2
    dk0 = -2*ddh-6*h*dh+2*h*r*r
    dk1 = -2*ddh-4*h*r*r-3*(h*dg+dh*g)
    dk2 = -6*h*D-dk1+ddg-6*(h*dg+dh*g)-3*g*dg
    v = 1+dv
    b = (v*v-1)/2
    kx = k1+k2*b
    e = v*v*(kx-dg*b)-k0-k1*b-k2*b*b/2
    de = v*v*(dk1+dk2*b-ddg*b)-dk0-dk1*b-dk2*b*b/2
    H = g*v**3/2+(g*g*v**6/4+e/3-r*r).sqrt()
    d = kx+v*v*k2-dg*(2*b+v*v)+6*g*v*H+3*g*g*v**4/2
    rho_plus_p = v*v*(kx-2*b*dg)+3*g*v**3*H
    acc = -(de+3*H*v**3*dg+3*v*v*g*(r*r-rho_plus_p/2)+3*H*rho_plus_p/v)/d
    spatial = kx+dg+4*g*H*v-g*g*v**4/2+2*g*acc
    return H,d,spatial,spatial/d,acc,(H*H-h*h)/(h*h+r*r)


def rows(name):
    with (ROOT/'data'/(name+'.csv')).open() as stream:
        return [list(map(float,row.values())) for row in DictReader(stream)]


def verify():
    states,(_,h_inf) = parent.solve(80000)
    r,B = next(a[:2] for t,a,_ in states if t == .520)
    cone = rows('cutoff')
    assert len(cone)==401
    for i,(dv,*published) in enumerate(cone):
        assert dv == (i-300)*2e-9
        values = raw(Dec(r),Dec(B),Dec(dv))
        for a,b in zip(published,values):
            assert isclose(a,float(b),rel_tol=2e-9,abs_tol=1e-15), (i,a,b)
    # On the free tail the first correction to r/H_inf=sin(y) is O(y^7).
    window = rows('cutoff-window')
    assert len(window)==1025
    for i,(s,w,wpp,ml) in enumerate(window):
        assert s == (14+i/256)/16
        x = Dec(s)*16-14
        if x==0 or x==4 or 1<=x<=3:
            assert (w,wpp,ml)==(float(1<=x<=3),0.,0.)
            continue
        z = min(x,4-x)
        v = (1/z-1/(1-z)).exp()
        p = -1/z**2-1/(1-z)**2
        q = 2/z**3-2/(1-z)**3
        first = -v*p/(1+v)**2*(16 if x<1 else -16)
        second = 256*(2*v*v*p*p/(1+v)**3-v*(q+p*p)/(1+v)**2)
        h = Dec(1)/512
        t = Dec(s)*h
        r = Dec(h_inf)*(t-t**3/6+t**5/120)
        H = Dec(h_inf)*(1-t**2/2+t**4/24)
        curve = (second-2*H*h*first/r)*50/(h*h*r**4)
        threshold = Dec(h_inf)*(Dec(2).sqrt()*abs(curve)/(16*Dec(pi))).sqrt()
        for a,b in zip((w,wpp,ml),(1/(1+v),curve,threshold)):
            assert isclose(a,float(b),rel_tol=2e-9,abs_tol=1e-16), (i,a,b)
    print('verified',len(cone),'constraint data and',len(window),'window samples')


if __name__ == '__main__':
    intervals = arm(False)
    certificate(intervals)
    window_bounds(intervals)
    with localcontext() as ctx:
        ctx.prec=60
        verify()
