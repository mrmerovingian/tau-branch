"""Certified lower comparison for the normalised, switched differential receiver.

Every source and update is rounded down by rational arithmetic. This is
the linear limit, not a finite-amplitude nonlinear simulation. See
notes/pickup.md. The three stage locations use the same h as writer.py.
"""
from fractions import Fraction as Q
from functools import lru_cache
from math import factorial
from pathlib import Path
import csv

OUT=Path(__file__).resolve().parents[1]/'data'
H=Q(1,4096)
ELL=8*H
L=Q('.999')
FLOOR=10**28
SF=10**21
S0=Q(23,16)
S1=Q(14,16)


def down(x,unit=FLOOR):
    return Q(x*unit//1,unit)


@lru_cache(None)
def step(z):
    """Outward bounds for the smooth step S, with log odds (2z-1)/(z(1-z))."""
    if z<=0:return Q(0),Q(0)
    if z>=1:return Q(1),Q(1)
    if z>Q(1,2):
        lo,hi=step(1-z)
        return 1-hi,1-lo
    t=(1-2*z)/(z*(1-z))
    if t>=56:
        assert Q(8,3)**56>SF
        return Q(0),Q(1,SF)
    # The positive tail is less than twice its first omitted term.
    n=240
    val=Q(1)
    for i in range(n,0,-1):
        val=1+t*val/i
    tail=2*t**(n+1)/factorial(n+1)
    l=down(1/(1+val+tail),SF)
    u=min(Q(1),down(1/(1+val),SF)+Q(1,SF))
    assert 0<=l<=u<=1 and u-l<=Q(2,SF)
    return l,u


def switch(s,read):
    z=16*s
    return step(min(18-z,z-14) if read else min(23-z,z-20))


def move(y,dy,f,k,dx):
    # If y'' >= f+k*y, and all entries are nonnegative, y stays above its
    # left-end value. Integrate that constant acceleration twice.
    acc=f+k*y
    return down(y+dx*dy+dx*dx*acc/2),down(dy+dx*acc)


def rows(n=1024):
    assert n%32==0
    dx=Q(1,n)
    p=dp=d=dd=Q(0)
    for j in range(int((S0-S1)*n)+1):
        s=S0-j*dx
        w=switch(s,False)
        g=switch(s,True)
        # Pbar = h Hinf R P, Dbar = R D/ell. Recover field bounds at the
        # readout shell using sin(xi)<.27 and r >= L Hinf h s.
        ps=L*s*p/Q('.27')
        ds=L*s*H*ELL*d/Q('.27')
        signal=2*g[0]*ps*ds
        offset=2*g[0]*max(0,ps-Q('2e-5'))*max(0,ds-Q('2e-11'))
        yield (j,s,w[0],g[0],p,d,ps,ds,signal,offset)
        if s==S1:break
        w2=switch(s-dx,False)
        g2=switch(s-dx,True)
        lo,hi=min(w[0],w2[0]),max(w[1],w2[1])
        guard=max(g[1],g2[1])
        kp=(2*L*L-hi/2-guard)/s**2
        kd=(2*L*L-Q('1.5')*hi-guard)/s**2
        assert kp>=kd>0
        fp=Q('.12')*lo/(2*s**3)
        # Ignore any direct drive from earlier times where a common lower
        # bound on the free signal throughout all the target cones is absent.
        fd=Q('.07')*lo/s**2 if s<=Q(43,32) else Q(0)
        p,dp=move(p,dp,fp,kp,dx)
        d,dd=move(d,dd,fd,kd,dx)


def main():
    values=list(rows())
    with (OUT/'pickup.csv').open('w',newline='',encoding='utf-8') as f:
        out=csv.writer(f,lineterminator='\n')
        out.writerow('j s write read Pbar Dbar p d clear bias'.split())
        for line in values:
            out.writerow([line[0],*map(float,line[1:])])
    valid=[r for r in values if Q(31,32)<=r[1]<=Q(33,32)]
    assert len(valid)==65
    certified=[2*(r[6]*(r[1]-Q(1,1024))/r[1]-Q('2e-5'))*(r[7]*(r[1]-Q(1,1024))/r[1]-Q('2e-11')) for r in valid[:-1]]
    assert min(certified)>Q('9.48e-12')
    print('Between sample times',float(min(certified)))
    print('Rows',len(values),'min over readout box',list(map(float,map(min,zip(*valid)))))
    print('Centre',list(map(float,valid[32])))


if __name__=='__main__':
    main()
