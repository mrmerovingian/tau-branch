"""A closed FLRW bounce with a finite mixing epoch and two canonical ends.
Only the background is plotted. Existence at small nonzero signal is analytic.
"""
from math import pi,exp,sin,cos,atan2,sqrt
from pathlib import Path
import csv

OUT=Path(__file__).resolve().parents[1]/'data'
C0=1/100
ALPHA=.10
IN=-.70
READ=.85
ELL=1/512


def S(z):
    if z<=0:
        return 0.
    if z>=1:
        return 1.
    x=1/z-1/(1-z)
    w=exp(-abs(x))
    return w/(1+w) if x>0 else 1/(1+w)


def mixing(y):
    if y<0:
        return -mixing(-y)
    return -.5*y*(1-S((y-.5)/.1))-.65*S((y-.75)/.05)*(1-S((y-1.05)/.05))


def speed2(y):
    u=abs(y)
    g=1-S((u-.61)/.01)+S((u-.73)/.01)*(1-S((u-1.11)/.07))
    return 1/(1+.01*g)


def rhs(y,state):
    r,B=state[:2]
    C=mixing(y)
    H=B-C*r
    return -H,(1-C0*r**4)*r-C*B,sqrt(2*C0)*r*r,2*(r*r-H*H)


def step(y,x,h):
    def add(d,scale):
        return tuple(v+s*scale for v,s in zip(x,d))
    k1=rhs(y,x)
    k2=rhs(y+h/2,add(k1,h/2))
    k3=rhs(y+h/2,add(k2,h/2))
    k4=rhs(y+h,add(k3,h))
    return tuple(v+h*(a+2*b+2*c+d)/6 for v,a,b,c,d in zip(x,k1,k2,k3,k4))


def solve(N=10000):
    assert N%500==0
    state=(1.,0.,0.,0.)
    table=[]
    for k in range(2*N):
        y=k/N
        if k%(N//500)==0 and y<=1.24:
            table.append((y,*state))
        after=step(y,state,1/N)
        if after[0]<=0:
            lo,hi=0.,1/N
            for _ in range(48):
                mid=(lo+hi)/2
                if step(y,state,mid)[0]>0:
                    lo=mid
                else:
                    hi=mid
            r,B,psi,half=step(y,state,lo)
            return table,(y+lo,B,psi,2*half)
        state=after
    raise ArithmeticError('missing conformal endpoint')


def rows(table):
    for sign,entries in [(-1,table[:0:-1]),(1,table)]:
        for y,r,B,psi,half in entries:
            eta=y*sign
            B*=sign
            xi=pi/2+ALPHA-eta
            H=B-mixing(eta)*r
            m=H*sin(xi)
            g=r*cos(xi)
            yield (eta,r,B,H,xi,sin(xi)/r,m-g,m+g,atan2(B,r),speed2(eta),
                   psi*sign,2*(H-B),2*C0*r**6,sign*half)


def write(name,header,items):
    with (OUT/(name+'.csv')).open('w',newline='') as f:
        out=csv.writer(f,lineterminator='\n')
        out.writerow(header.split())
        out.writerows(items)


if __name__=='__main__':
    table,limits=solve()
    data=list(rows(table))
    write('transition','eta r Theta H xi R minus plus theta cs2 psi g N half_integral',data)
    write('transition-ends','T Hinf psi_inf ANEC',[limits])
    print('T, Hinf, psi_inf, ANEC',limits)
    for v in data:
        if v[0] in (IN,-.45,0.,.45,READ):
            print(v[0],'a,H,R,k-,k+', (1/v[1],v[3],*v[5:8]))
