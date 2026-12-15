"""Independent quadrature with no C' in either ODE, validate archived rows."""
from csv import DictReader
from math import exp, tanh
from pathlib import Path
from fractions import Fraction as F

ROOT=Path(__file__).resolve().parents[1]/'data'


def profile(t):
    for l,h,a,b in ((-.14,-.12,0,1.1),(-.06,-.04,1.1,0),(.23,.27,0,-3.5),(.52,.56,-3.5,0)):
        if l<t<h:
            u=(t-l)/(h-l)
            if min(u,1-u)<1.e-8:
                return (a if u<.5 else b),0.
            z=.5*(1/(1-u)-1/u)
            slope=(u**-2+(1-u)**-2)/(h-l)
            e=exp(-abs(2*z))
            return a+(b-a)*(.5+.5*tanh(z)), (b-a)*slope*e/(1+e)**2
    return (1.1 if -.12<=t<=-.06 else -3.5 if .27<=t<=.52 else 0.),0.


def advance(t,state,step,m):
    def dot(x,s):
        r,b,y,z=s
        c=profile(x)[0]
        # z=y'-m C y. Ascending derivative never appears on the RHS.
        return (c*r-b,r-r**5/100-c*b,z+m*c*y,
                (m*(r**4/100+(1-m)*c*c)-1)*y-m*c*z)
    def shift(k,s):
        return [v+s*w for v,w in zip(state,k)]
    a=dot(t,state)
    b=dot(t+step/2,shift(a,step/2))
    c=dot(t+step/2,shift(b,step/2))
    d=dot(t+step,shift(c,step))
    return shift([i+2*j+2*k+l for i,j,k,l in zip(a,b,c,d)],step/6)


def quantities(t,state,m):
    r,b,y,z=state
    c,cp=profile(t)
    U=cp+c**2+r**4/100
    scalar=6*(2*(r*r+(b-c*r)**2)-r*r*U)
    return r,U,y,z+m*c*y,scalar


def solve(a,m,table,n):
    h=1/n
    j0=round(a*n)
    state=[1.,0.,0.,0.]
    for j in range(-j0):
        state=advance(-j*h,state,-h,m)
    state[3]=1.
    r0=state[0]
    moment=state[0]*quantities(a,state,m)[-1]
    result=None
    for j in range(j0,j0+n//1000*len(table)):
        if j%(n//1000)==0:
            row=table[(j-j0)//(n//1000)]
            assert abs(float(row['eta'])-j*h)<1.e-12
            for x,key in zip(quantities(j*h,state,m),('r','U','y','slope','scalar')):
                assert abs(x-float(row[key]))<3.e-7*(1+abs(x)), (a,j,x,key,row[key])
        after=advance(j*h,state,h,m)
        if result is None and after[2]<=0:
            left,right=0,h
            for _ in range(38):
                mid=(left+right)/2
                if advance(j*h,state,mid,m)[2]>0:
                    left=mid
                else:
                    right=mid
            root=j*h+right
            r,u,y,v,curv=quantities(root,advance(j*h,state,right,m),m)
            assert abs(y)<1.e-10 and v<0
            result=(root,v,moment-v*r*curv,r0-v*r)
        state=after
    return result


def main():
    with (ROOT/'barrier.csv').open() as f:
        rows=list(DictReader(f))
    with (ROOT/'barrier-bounds.csv').open() as f:
        cert=list(DictReader(f))
    assert [r['tag'] for r in cert]==list('ABC')
    for c,(a,m) in zip(cert,[(-.13,3.),(-.05,3.),(-.199,2.1)]):
        assert float(c['start'])==a and float(c['m'])==m
        data=[r for r in rows if r['tag']==c['tag']]
        fine=solve(a,m,data,24000)
        coarse=solve(a,m,data,12000)
        for x,y in zip(fine,coarse):
            assert abs(x-y)<5.e-9*(1+abs(x))
        assert F(c['lo'])==F(int(c['cell_first']),int(c['n']))<fine[0]
        assert F(c['hi'])==F(int(c['cell_after']),int(c['n']))>fine[0]
        for x,key in zip(fine[1:],('slope','moment','demand')):
            assert int(c[key+'_lo'])/int(c['scale'])<x<int(c[key+'_hi'])/int(c['scale'])
        print(c['tag'],fine)
    print(len(rows),'samples, both quadratures agree')


if __name__=='__main__':
    main()
