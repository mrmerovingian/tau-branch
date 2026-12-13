"""Independent position- and frequency-space quadratures for a conformal coherent bit."""
import math
from transit import save
from math import pi, exp, log, sqrt, fsum, cos

KAPPA=2.13
RHO=.41
SIZE2=3*KAPPA/(8*pi*RHO)
MASS=SIZE2*KAPPA/2  # Mc R_b / hbar
SCHUR=8/(5*pi)
N95=-log(.19)/4


def pulse(z):
    return exp(1-1/(1-z*z)) if abs(z)<1 else 0.


def slope(z):
    return -2*z*pulse(z)/(1-z*z)**2 if abs(z)<1 else 0.


def quad(a,b,n):
    assert n%2==0
    h=(b-a)/n
    return [(a+h*i,(1 if i in (0,n) else 4 if i%2 else 2)*h/3) for i in range(n+1)]


def real_space(n):
    grid=[(x,w,pulse(x)) for x,w in quad(-1,1,n)]
    # J=1/2 integral_R² |F(x)-F(y)|²/(x-y)². Outside contributions exact.
    inner=fsum(w*v*((fx-fy)/(x-y) if x!=y else slope(x))**2
               for x,w,fx in grid for y,v,fy in grid)
    outer=fsum(w*fx**2/(1-x*x) for x,w,fx in grid if abs(x)<1)
    return inner/2+2*outer


def frequencies(n,limit):
    grid=[(x,w*pulse(x)) for x,w in quad(0,1,n)]
    moments=[]
    for q,w in quad(0,limit,limit*n//10):
        f=2*fsum(a*cos(q*x) for x,a in grid)
        moments.append((q,w*f*f))
    return [fsum((q**m)*weight for q,weight in moments) for m in (0,1,2)]


def risk(n):
    trace=sqrt(-math.expm1(-4*n))
    return .5*exp(-4*n)/(1+trace)


def record(d):
    n=SCHUR*d*MASS
    return dict(radius=d,N_max=n,success_max=1-risk(n),energy_ratio=N95/n,
                min_Rb_planck=sqrt(2*N95/(SCHUR*d*KAPPA)),
                max_rho_planck=RHO*n/N95)


def main():
    checks=[]
    for n,limit in [(128,80),(256,160),(512,320),(1024,640)]:
        real=real_space(n)
        m0,freq,m2=frequencies(n,limit)
        norm=pi*fsum(w*pulse(x)**2 for x,w in quad(-1,1,n))
        deriv=pi*fsum(w*slope(x)**2 for x,w in quad(-1,1,n))
        checks.append(dict(n=n,q_max=limit,J_real=real,J_freq=freq,error_0=m0-norm,error_2=m2-deriv))
        print(checks[-1],flush=True)
    save('coherent-check.csv',checks)
    save('coherent.csv',[record(i/1000) for i in range(1,1001)])
    print('N95',N95,'M',MASS,'d=.04',record(.04),'d=1',record(1))
    n=4e-12*SIZE2*real
    alpha95=1e-6*sqrt(N95/n)
    print('nominal N',n,'p',risk(n),'required alpha',alpha95,
          'energy at bounce/M',8*deriv*alpha95**2/(KAPPA*.04))


if __name__=='__main__':
    main()
