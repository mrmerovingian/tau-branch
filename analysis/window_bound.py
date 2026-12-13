"""Exact, outward bounds for the qOS direct radial transmission window."""
from fractions import Fraction as Q
from math import factorial
import csv
from transit import DATA

GRID=(Q(3),Q(31,10),Q(7,2),Q(4),Q(5),Q(6),Q(8),Q(10),Q(49,4),Q(13),Q(16))
SCALE=10**15
PI_LO=Q('3.14159')


def cube_floor(r):
    a=(r.numerator*SCALE**3)//r.denominator
    n=1<<((a.bit_length()+2)//3)
    while True:
        y=(2*n+a//(n*n))//3
        if y>=n:
            assert n**3<=a<(n+1)**3
            return n
        n=y


def eta_lower(t,n):
    # t=x_+^2. Decreasing integrand on [0,1], increasing in t.
    a=1/t
    value=sum(cube_floor(1/((1+a)**2*(a+Q(j*j,n*n)))) for j in range(1,n+1))
    return Q(2*value,3*n*SCALE)


def kappa_upper(t):
    return Q(cube_floor((1+t)**4/t**3)+1,SCALE)


def probability_upper(n):
    # Odd Taylor polynomial underestimates exp(-4n). Round up the square root.
    low=sum((-4*n)**j/factorial(j) for j in range(12))
    assert 0<low<=1
    lo,hi=0,SCALE
    while hi-lo>1:
        mid=(lo+hi)//2
        if Q(mid,SCALE)**2<1-low:
            lo=mid
        else:
            hi=mid
    assert Q(hi,SCALE)**2>=1-low
    return (1+Q(hi,SCALE))/2


def records(n=4096):
    intervals=[]
    for a,b in zip(GRID,GRID[1:]):
        eta=eta_lower(a,n)
        k=kappa_upper(b)
        d=max(0,1-eta)
        N=3*k*k*d/(10*PI_LO**2*Q('.41'))
        intervals.append((a,b,k,eta,d,N,probability_upper(N)))
    assert eta_lower(GRID[-1],n)>1
    return intervals


def rounded(q,upper=True):
    n=10**10
    i=-((-q*n)//1) if upper else (q*n)//1
    return str(i//n)+'.'+str(i%n).zfill(10)


def main():
    rows=records()
    for row in rows:
        print(*(round(float(x),8) for x in row))
    assert max(row[-1] for row in rows)<Q('.8025')
    assert eta_lower(Q(49,4),4096)>Q('.96') and kappa_upper(Q(49,4))<Q('2.56')
    fixed=probability_upper(3*Q('2.56')**2*Q('.04')/(10*PI_LO**2*Q('.41')))
    print('d=.04',rounded(fixed),'t>=16 excluded by eta>=',rounded(eta_lower(Q(16),4096),False))
    with (DATA/'window-bound.csv').open('w',newline='') as file:
        w=csv.writer(file,lineterminator='\n')
        w.writerow(['t_left','t_right','kappa_upper','eta_lower','d_upper','N_upper','success_upper'])
        w.writerows([[rounded(x,i!=3) for i,x in enumerate(r)] for r in rows])


if __name__=='__main__':
    main()
