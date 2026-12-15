"""Outward integer interval certificate for Maxwell energy on the FLRW diamond.
The variable z=(T-0.02)/0.02 runs from -1 to 6/5. No floating point in proof().
"""
import csv
from math import isqrt
from pathlib import Path

ROOT=Path(__file__).resolve().parents[1]
S=10**22
N=5000
DEN=1<<36


class Box:
    """Closed interval with endpoints in 10^-22. Literals are exact integers."""
    __slots__=('lo','hi')

    def __init__(self,lo,hi):
        assert lo<=hi
        self.lo,self.hi=lo,hi

    def __neg__(self):
        return Box(-self.hi,-self.lo)

    def __add__(self,y):
        if isinstance(y,int):
            return Box(self.lo+y*S,self.hi+y*S)
        return Box(self.lo+y.lo,self.hi+y.hi)

    __radd__=__add__

    def __sub__(self,y):
        return self+-y

    def __rsub__(self,y):
        return -self+y

    def __mul__(self,y):
        if isinstance(y,int):
            return Box(self.lo*y,self.hi*y) if y>=0 else Box(self.hi*y,self.lo*y)
        vals=self.lo*y.lo,self.lo*y.hi,self.hi*y.lo,self.hi*y.hi
        return Box(min(vals)//S,-(-max(vals)//S))

    __rmul__=__mul__

    def __truediv__(self,y):
        if isinstance(y,int):
            assert y>0
            return Box(self.lo//y,-(-self.hi//y))
        assert y.lo>0
        return self*Box(S*S//y.hi,-(-S*S//y.lo))

    def sq(self):
        lo=0 if self.lo<=0<=self.hi else min(self.lo**2,self.hi**2)
        return Box(lo//S,-(-max(self.lo**2,self.hi**2)//S))

    def exp(self):
        def ends(x):
            # (1+x/n)^n <= exp(x) <= (1-x/n)^(-n)
            if x<=-80*S:
                return 0,1
            assert -DEN*S<x<DEN*S
            a=S+x//DEN
            b=-(-S*S*DEN//(S*DEN-x))
            for _ in range(36):
                a=a*a//S
                b=-(-b*b//S)
            return a,b
        return Box(ends(self.lo)[0],ends(self.hi)[1])

    def pretty(self):
        return self.lo/S,self.hi/S


ONE=Box(S,S)
BETA=4*ONE/5
PI=Box(31415926535897932384626,31415926535897932384627)


def root(x):
    return Box(isqrt(x.lo*S),isqrt(x.hi*S)+1)


def profile(n):
    assert n%10==0
    def value(i):
        p=4*i*(n-i)
        return ONE-n*n*ONE/p

    grid=[Box(0,0)]+[value(i).exp() for i in range(1,n//2+1)]
    cells=[Box(x.lo,y.hi) for x,y in zip(grid,grid[1:])]
    cells+=cells[::-1]
    norm=sum(cells)/n
    prefix=0*ONE
    p=[]
    for j,f in enumerate(cells):
        right=prefix+f/n
        cdf=Box(prefix.lo,right.hi)/norm
        p.append((Box(max(0,cdf.lo),min(S,cdf.hi)),f/norm))
        prefix=right
    return p,norm


def background(n):
    # h = d log a / dz, d = dh/dz, m = a^3
    profile_cells,norm=profile(n)
    D0=root((65**3)*ONE/100**3)
    hh={}
    for j,(s,ds) in enumerate(profile_cells):
        t=Box(j*S,(j+1)*S)/n
        fac=ONE/(50*D0-3*t/2)
        hh[j-n]=(-fac*(1-s),fac*ds-3*fac.sq()*(1-s)/2)
        hh[j]=(BETA*s,BETA*ds)
    for j in range(n,6*n//5):
        hh[j]=(BETA,0*ONE)
    out={}
    for start,stop,step in ((-1,-n-1,-1),(0,6*n//5,1)):
        loga=0*ONE
        for j in range(start,stop,step):
            h,d=hh[j]
            nxt=loga+(step*h)/n
            a3=(3*Box(min(loga.lo,nxt.lo),max(loga.hi,nxt.hi))).exp()
            out[j]=(h,d,a3)
            loga=nxt
    return out,norm


def integrate(table,n,start):
    left,right=start*n//2,6*n//5
    inv=n*ONE/(right-left)
    totals=[0*ONE for _ in range(4)]
    for j in range(left,right):
        h,d,m=table[j]
        y=Box((j-left)*S,(j+1-left)*S)/(right-left)
        z=y*(1-y)
        g=16*z.sq()
        gp=32*z*(1-2*y)*inv
        gpp=32*(1-6*z)*inv.sq()
        # Curvature counterterm integrated by parts twice. Boundary terms vanish.
        vals=(g.sq()*d,(gpp+h*gp).sq(),g.sq()*d*h.sq(),
              -2*d*(2*gp.sq()+2*g*gpp+6*h*g*gp+6*g.sq()*d))
        for i,v in enumerate(vals):
            totals[i]+=m*v
    return [v/n for v in totals]


def proof(n=N):
    table,norm=background(n)
    a,b=(integrate(table,n,k) for k in (-2,-1))
    assert a[3].hi<0<b[3].lo
    # Multiply inequality A by K_B and inequality B by -K_A.
    D,Q,J=[x*b[3]-y*a[3] for x,y in zip(a[:3],b[:3])]
    assert D.lo>0 and Q.lo>0 and J.lo>0
    coeff=3*PI*D/(5000*(Q+31*J/60))
    return norm,a,b,coeff


def export():
    norm,a,b,c=proof()
    print('normalisation',norm.pretty())
    print('exact enclosure, universal Maxwell coefficient',c.pretty())
    with (ROOT/'data/quantum.csv').open('w',newline='') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(['sample','name','lower','upper','integer_lo','integer_hi'])
        for key,items in [('A',a),('B',b),('joint',[c])]:
            for name,v in zip('DQJK' if key!='joint' else 'C',items):
                print(key,name,v.pretty())
                w.writerow((key,name,*v.pretty(),v.lo,v.hi))


if __name__=='__main__':
    export()
