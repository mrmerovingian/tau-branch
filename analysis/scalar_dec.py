"""Canonical homogeneous field on the inner part of the DEC background, 8 pi G=1."""
from math import sqrt, cos, acos
from autonomy import integral
from certify_dec import h, charge, S, d2
from transit import save


H,Q,SWITCH,D=map(float,(h,charge,S,d2))
LIMIT=acos((1-H*SWITCH)/sqrt(D))/sqrt(H)


def A(eta):
    return (1-sqrt(D)*cos(sqrt(H)*eta))/H


def field_prime(eta):
    r=A(eta)
    return sqrt(6*r-4*Q)/r


def sample(eta,n=384):
    r=A(eta)
    phi=integral(field_prime,eta,n)
    return dict(eta=eta,r=r,phi=phi,phi_dot=field_prime(eta)/r,
                potential=(3*r-Q)/r**4,barotropic_cs2=-2*Q/(3*(3*r-2*Q)),canonical_cs2=1)


if __name__=='__main__':
    data=[sample(i*LIMIT/120) for i in range(-120,121)]
    save('dec-field.csv',data)
    b=A(0)
    curvature=(4*Q-9*b)*(Q-b)/(b**4*(6*b-4*Q))
    print(data[120],data[-1],curvature)
