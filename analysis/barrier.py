"""Focusing test on the finite transmitted ray, smooth closed FLRW profile.
The CSV trajectories illustrate the test. Integer enclosures of first zeros and
endpoint weights can be reproduced without using those trajectories.
"""
import csv
from pathlib import Path

if __package__:
    from . import focusing, vacuum
    from .quantum import Box, ONE, S
else:
    import focusing, vacuum
    from quantum import Box, ONE, S

ROOT=Path(__file__).resolve().parents[1]
# Identifier, first zero × 1000, ten times the coefficient m, enclosing bracket
TRIALS=(('A',-130,30,410,420),('B',-50,30,458,468),('C',-199,21,536,594))
N=80000


def profile(j,n,past):
    if past or j<=n//2:
        return vacuum.profile(j,n,past)
    s,d=vacuum.gate(56*n//100-j,n//25)
    return 7*s/2,175*d/2


def cells(n):
    """Cell enclosures of U, and r times dimensionless scalar curvature."""
    assert n%1000==0
    out={}
    for past,steps in ((True,n//5),(False,3*n//5)):
        r,b=ONE,0*ONE
        x,y=profile(0,n,past)
        for j in range(steps):
            a,c=profile(j+1,n,past)
            p,dc=vacuum.span(x,a),vacuum.span(y,c)
            x,y=a,c
            v=(n*b+r)/(n-p)
            z=r-(p*r+v)/n
            assert z.lo>0 and r.hi<=S and b.lo>=0
            R,B=Box(z.lo,r.hi),Box(b.lo,v.hi)
            H=B+p*R
            U=dc+p.sq()+R.sq().sq()/100
            out[-1-j if past else j]=U,6*R*(2*(H.sq()+R.sq())-R.sq()*U),R
            r,b=r-H/n,b+((1-R.sq().sq()/100)*R+p*B)/n
    return out


def absmax(x):
    return max(-x.lo,x.hi)


def solve_interval(trial,table,n):
    name,start,m,lo,hi=trial
    factor=n//1000
    y,v=0*ONE,ONE
    hits=[]
    for i in range(start*factor,hi*factor):
        u,rR,r=table[i]
        V=m*u/10-1
        # Enclose sup |y| before computing the integral equation bounds.
        a=absmax(V)
        cap=(n*n*absmax(y)+n*absmax(v))*S
        den=n*n*S-a
        assert den>0
        limit=-(-cap//den)
        vspan=v+Box(0,S)*V*Box(-limit,limit)/n
        yspan=y+Box(0,S)*vspan/n
        accel=V*yspan
        if i<lo*factor:
            assert yspan.lo>0 or vspan.lo>0
        else:
            assert vspan.hi<0
            if yspan.lo<=0<=yspan.hi:
                hits.append((i,vspan,rR,r))
        yn,vn=y+v/n+accel/(2*n*n),v+accel/n
        if i+1==lo*factor:
            assert yn.lo>0
        y,v=yn,vn
    assert y.hi<0 and hits
    left=hits[0][0]
    right=hits[-1][0]+1
    def enclose(j):
        return Box(min(h[j].lo for h in hits),max(h[j].hi for h in hits))
    derivative=enclose(1)
    first=table[start*factor][1]
    second=enclose(2)
    moment=first-derivative*second
    demand=table[start*factor][2]-derivative*enclose(3)
    if name=='A':
        assert moment.hi<-400*S
    if name=='B':
        assert moment.lo>600*S
    return dict(tag=name,start=start/1000,m=m/10,lo=left/n,hi=right/n,
                cell_first=left,cell_after=right,n=n,
                slope_lo=derivative.lo,slope_hi=derivative.hi,
                demand_lo=demand.lo,demand_hi=demand.hi,
                moment_lo=moment.lo,moment_hi=moment.hi,scale=S)


def proof(n=N):
    table=cells(n)
    return [solve_interval(trial,table,n) for trial in TRIALS]


def integrate(trial,n=16000):
    name,start,m,lo,hi=trial
    factor=n//1000
    assert factor*1000==n
    # Compute background at the initial point, then integrate y and y'.
    g=(1.,0.,0.,0.,0.)
    for i in range(-start*factor):
        g=focusing.advance(-i/n,g,-1/n)
    state=g[:2]+(0.,1.)
    def rhs(t,z):
        r,b,y,v=z
        c,dc=focusing.profile(t)
        return c*r-b,r*(1-.01*r**4)-c*b,v,((dc+c*c+.01*r**4)*m/10-1)*y
    def add(k,t):
        return tuple(a+b*t for a,b in zip(state,k))
    values=[]
    for j in range(start*factor,hi*factor+1):
        t=j/n
        r,b,y,v=state
        if j%factor==0:
            c,dc=focusing.profile(t)
            u=dc+c*c+.01*r**4
            values.append(dict(tag=name,eta=t,r=r,U=u,y=y,slope=v,
                               scalar=6*(2*((b-c*r)**2+r*r)-r*r*u)))
        h=1/n
        k=rhs(t,state)
        l=rhs(t+.5*h,add(k,.5*h))
        f=rhs(t+.5*h,add(l,.5*h))
        a=rhs(t+h,add(f,h))
        state=add([x+2*z+2*q+s for x,z,q,s in zip(k,l,f,a)],h/6)
    return values


def write(name,rows):
    with (ROOT/'data'/('barrier'+name+'.csv')).open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=rows[0].keys(),lineterminator='\n')
        w.writeheader()
        w.writerows(rows)


if __name__=='__main__':
    cert=proof()
    for row in cert:
        print(row)
    write('-bounds',cert)
    write('',[r for trial in TRIALS for r in integrate(trial)])
