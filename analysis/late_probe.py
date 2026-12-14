"""Поздний локальный датчик в однородной пыли. Все энергии в единицах ħc/R_b."""
from math import exp, fsum, log, pi, sin, sqrt

from central import shape
from coherent import MASS, pulse, quad
from transit import save

U = 0.88
D = 0.04


def third(z):
    if abs(z) >= 1:
        return 0.0
    t = 1 / (1 - z*z)
    a = -2*z*t**2
    da = -2*t**2 - 8*z*z*t**3
    dda = -24*z*t**3 - 48*z**3*t**4
    return (a**3 + 3*a*da + dda) * pulse(z)


def half_norm(grid, f, df):
    # 1/2 ∬ [(f(x)−f(y))/(x−y)]² dx dy с точным вкладом дополнения.
    inside = fsum(w*v*((a-b)/(x-y) if x != y else da)**2
                  for (x,w),a,da in zip(grid,f,df)
                  for (y,v),b in zip(grid,f))
    outside = fsum(w*a*a/(1-x*x) for (x,w),a in zip(grid,f) if abs(x)<1)
    return inside/2 + 2*outside


def moments(n):
    grid = quad(-1, 1, n)
    p, q = zip(*(shape(x) for x,_ in grid))
    r = [third(x) for x,_ in grid]
    i,k,k3 = [fsum(w*x*x for (_,w),x in zip(grid,f)) for f in (p,q,r)]
    j3 = half_norm(grid,p,q)
    j5 = half_norm(grid,q,r)
    a = 4*U**2/(3*D**2)
    return dict(N=n,I=i,K=k,K3=k3,J3=j3,J5=j5,
                S=(j3+a*j5)/(4*pi),M=D*(i+a*k)/4,L=(k+a*k3)/(4*D))


def readout(m, budget):
    # Три равные доли для записи, измерения и ограничения общего фона.
    energy = budget*MASS/3
    gamma = sqrt(energy/m["L"])
    zeta = sqrt(energy*D/m["I"])
    mu = zeta*m["I"]
    second = (sqrt(m["M"]*energy)+sqrt(m["S"]+m["M"]*energy))**2
    phase = 2*gamma*mu
    if phase > pi or 2*gamma**2*second > 1:
        raise ValueError("Условия нижней оценки нарушены")
    lower = (1-2*gamma**2*second)*sin(phase)
    vacuum = exp(-2*gamma**2*m["S"])*sin(phase)
    return dict(budget=budget,energy=energy,zeta=zeta,gamma=gamma,mu=mu,
                second_bound=second,TV_min=lower,P_min=(1+lower)/2,
                info_min=lower**2/(2*log(2)),TV_vac=vacuum,P_vac=(1+vacuum)/2)


def main():
    rows = []
    for n in (256,512,1024,2048):
        m = moments(n)
        for b in (0.,1e-4,.01,1.):
            rows.append({**m,**readout(m,b)})
    save("late-probe.csv",rows)
    print(rows[-1])


if __name__ == "__main__":
    main()
