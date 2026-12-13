"""Vacuum gap + chiral QEI. Outward rational bounds for a single direct packet."""
from fractions import Fraction as Q
from math import isqrt
from transit import save
from functools import lru_cache

LO,HI=Q('3.14159'),Q('3.14160')
S=10**14


def sqrt_up(x):
    assert x>=0
    return Q(isqrt(x.numerator*S*S//x.denominator)+1,S)


def ceiling(e,a,tail=Q(0)):
    x=1/a
    # a atanh(1/a)-1. Geometric majorant for the positive remainder.
    n=256
    b=sum(x**(2*i)/(2*i+1) for i in range(1,n))
    b+=x**(2*n)/((2*n+1)*(1-x*x))
    c=a*a*e+b/(6*LO)+tail
    q=min(Q(1,2),sqrt_up(e*c))
    p=Q(1,2)+sqrt_up(q*(1-q))
    n95=Q(1,2)-sqrt_up(Q(19,400))
    return dict(e=e,a=a,C_upper=c,excitation=q,success=min(1,p),
                tail95_lower=max(0,n95*n95/e-c) if e else 0)


@lru_cache(maxsize=None)
def rotated(k):
    # I = integral_0^1 1/(k+(1-k)z^2) dz. Bound either sign of the remainder.
    r=(k-1)/k
    assert abs(r)<1
    n=256
    v=sum(r**j/(2*j+1) for j in range(n))/k
    err=abs(r)**n/(k*(2*n+1)*(1-abs(r)))
    lo,hi=v-err,v+err
    # beta = 1/24 + k(1+I)((k-1)I-1)/(6 pi^2)
    # Use all corners and round the two upper bounds outward.
    beta=max(Q(1,24)+k*(1+i)*((k-1)*j-1)/(6*p*p)
             for p in (LO,HI) for i in (lo,hi) for j in (lo,hi))
    return Q(int((1+hi)*S/LO)+1,S),Q(int(beta*S)+1,S)


def conjugate(e):
    variants=[]
    for k in map(Q,('.55','.705','.85','1','1.5','2.05')):
        a,beta=rotated(k)
        variants.append((a*e+beta,k,a,beta))
    q,k,a,beta=min(variants)
    n95=Q(1,2)-sqrt_up(Q(19,400))
    assert q<Q(1,2)
    return dict(ref=q,ref_success=Q(1,2)+sqrt_up(q*(1-q)),k=k,A=a,beta=beta,
                delta95=(n95-q)/(a*k))


def required(p):
    n=Q(1,2)-sqrt_up(p*(1-p))
    k=Q('4.36') if p==1 else Q('3.15')
    a,beta=rotated(k)
    return (n-beta)/a


def records():
    fixed=lambda k:3*k*k*Q('.04')/(16*LO*Q('.41'))
    for name,e,a in [('any',Q('.113703')*5*HI/8,Q('1.05')),
                     ('width',fixed(Q('2.56')),Q('1.2')),
                     ('base',fixed(Q('2.13')),Q('1.2'))]:
        for percent in range(101):
            row=ceiling(e*percent/100,a)
            row.update(conjugate(row['e']))
            row['bound']=min(row['ref_success'],row['success']) if percent else Q(1,2)
            yield dict(case=name,budget=percent,**{k:float(v) for k,v in row.items()})


if __name__=='__main__':
    rows=list(records())
    save('radial.csv',rows)
    for p in (Q('.95'),Q(1)):
        print('minimum dE for',p, float(required(p)))
    for row in rows[100::101]:
        print(row)
