"""Necessary amplitudes in conditional models, and pure-loss bounds."""
from csv import DictWriter
from math import asin,erf,log1p,expm1,pi,sqrt
from pathlib import Path

DATA=Path(__file__).resolve().parents[1]/'data'
S=2.66e-14
T=1.e-15
V=1.31e-4
K=1.33e15


def constraints():
    for p in (.75,.95,.99):
        delta=2*p-1
        alpha=asin(delta)
        for j in range(71):
            h=8*pi*10.**(-2*j)
            for excess in (0.,1.e-6,1.):
                quantum=alpha*h/(sqrt(2)*(sqrt(S*h+excess*T)+sqrt(excess*T)))
                vacuum=sqrt(-log1p(-delta*delta)*h/(2*S))
                yield dict(p=p,j=j,h=h,excess=excess,quantum=quantum,vacuum=vacuum,
                           necessary=quantum if excess else vacuum)


def gravity():
    for p in (.75,.95,.99):
        alpha=asin(2*p-1)
        for fraction in (1.,.01):
            for j in range(81):
                eps=10**(-1-j/4)
                rho=2.e-18+(6*1.0151+.5)*eps+3*eps**2
                budget=rho*V/fraction
                critical=8*pi*alpha*sqrt(K/budget)
                yield dict(p=p,fraction=fraction,eps=eps,rho=rho,budget=budget,
                           critical=critical,at46=critical*1e-92)


def loss():
    for t in (.5,1.,1.5,2.):
        for n in (0,1,10,100):
            for j in range(100):
                eta=j/100
                z=eta/(1-eta)
                top=(1+sqrt(-expm1(-z*t*t)))/2
                vacuum=(1+sqrt(-expm1(-eta*t*t)))/2
                v=(sqrt(n+1)+sqrt(n))**-2
                # A single squeezed mode with a photon budget 2n.
                v2=(sqrt(2*n+1)+sqrt(2*n))**-2
                homodyne=(1+erf(sqrt(eta/2)*t/sqrt(1-eta+eta*v2)))/2
                thermal=z*v
                witness=max(.5,top-thermal/(1+thermal))
                yield dict(t=t,n=n,eta=eta,top=top,vacuum=vacuum,homodyne=homodyne,
                           witness=witness,best=max(vacuum,homodyne,witness))


if __name__=='__main__':
    for name,fn in [('slice-energy',constraints),('slice-gravity',gravity),('shift-loss',loss)]:
        rows=list(fn())
        with (DATA/(name+'.csv')).open('w',newline='') as out:
            w=DictWriter(out,rows[0].keys(),lineterminator='\n')
            w.writeheader()
            w.writerows(rows)
        print(name,len(rows))
