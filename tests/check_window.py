"""Independent exact upper bound using the original x integration, with different partitions."""
from fractions import Fraction as Q
from math import factorial
import csv
from check_bit import eta_bounds, root_interval, ROOT

RHO=Q('.41')


def kappa(t):
    return root_interval((1+t)**4/t**3,3)[1]


def eta(t):
    return eta_bounds(root_interval(t,2)[0],2048,kappa(t))[0]


def success_below(n,target):
    # Taylor series of exp(+4n) plus a geometric bound for all omitted terms.
    z=4*n
    assert 0<=z<1
    high=sum(z**j/factorial(j) for j in range(10))+z**10/factorial(10)/(1-z/11)
    return high*4*target*(1-target)<1


def check():
    # Machin identity, alternating lower bound.
    pi=Q('3.14159')
    assert 16*sum((-1)**j*Q(1,5)**(2*j+1)/(2*j+1) for j in range(6))-Q(4,239)>pi
    grid=list(map(Q,['3','3.12','3.36','3.8','4.5','5.8','7.5','10','12.25','15']))
    assert eta(grid[-1])>1
    N=max(3*kappa(b)**2*(1-eta(a))/(10*pi**2*RHO) for a,b in zip(grid,grid[1:]))
    assert success_below(N,Q('.8025'))
    assert eta(Q(49,4))>Q('.96') and kappa(Q(49,4))<Q('2.56')
    assert success_below(3*Q('2.56')**2*Q('.04')/(10*pi**2*RHO),Q('.6368'))
    with (ROOT/'data/window-bound.csv').open() as file:
        rows=[list(map(Q,r)) for r in list(csv.reader(file))[1:]]
    assert len(rows)==10 and rows[0][0]==3 and rows[-1][1]==16
    assert all(r[1]==s[0] for r,s in zip(rows,rows[1:]))
    for a,b,k,e,d,n,p in rows:
        assert a<b and k**3>=(1+b)**4/b**3 and 1-e<=d
        assert n<Q('.113703') and p<Q('.8025')
        assert success_below(n,Q('.8025'))
    print('Uniform bounds at all supercritical masses, independent N upper bound',float(N))


if __name__=='__main__':
    check()
