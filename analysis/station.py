"""Статическая станция, входящий поток Вайдьи и первая встреча с шаром."""
from math import pi, sqrt

from autonomy import integral, root
from branch import C, K, LAM, distance, potential, time
from transit import rk, save


RS = ((K+sqrt(K*K-32*LAM*C))/(4*LAM))**(1/3)
FS = potential(RS)
RESIDUAL = 1e-5
DELTA = 1e-12
T = 1e-3
ETA_I = -0.95


def radial_derivative(r, m):
    return (K+2*m)/r**2 - 4*C/r**5 - 2*LAM*r


def emission(v, delta):
    """Добавка к массе и dm/dv. В обоих опытах излучается один сорт."""
    x = min(1., max(0., v/T))
    return delta*x**3*(10-15*x+6*x*x), delta*30*x*x*(1-x)**2/T


def station(v, delta):
    m, rate = emission(v, delta)
    total = RESIDUAL+delta
    b, c = sqrt(FS-2*m/RS), sqrt(FS-2*total/RS)
    # Рационализация разностей корней при малой массе излучения.
    gap = 2*(total-m)/(RS*(b+c))
    sigma = gap/(4*pi*RS)
    ratio = (FS/(b*c)-1)/4 - rate/(2*b**3*gap)
    return dict(Rs=RS, M_out=total, m=m, dm_dv=rate,
                F_in=b*b, F_out=c*c, sigma=sigma, pressure=sigma*ratio,
                p_over_sigma=ratio, E_local=2*m/(sqrt(FS)+b))


def initial():
    ri = root(lambda r: distance(r,n=2048)+ETA_I, 2.07, 2.072)
    def slope(x):
        z = sqrt(1-potential(ri+x))
        return 1/(z*(1+z))
    delay = integral(slope, RS-ri, 128)
    return ri, -time(ri), delay


def trace(delta=DELTA, steps=1024, samples=32):
    """W = Γ − U. Интегралы малых энергий и 1 − Γ считаются независимо."""
    if not 0 <= delta <= DELTA or steps <= 0 or samples <= 0 or steps % samples:
        raise ValueError("Проверьте диапазон массы и кратность сетки")
    ri, ti, delay = initial()
    def rhs(v, state):
        r, w = state[:2]
        m, rate = emission(v, delta)
        F = potential(r)-2*m/r
        return ((F-w*w)/2, w*radial_derivative(r,m)/2, 1/w,
                sqrt(FS-2*m/RS), rate/w, rate/(r*w))
    state = (ri, 1+sqrt(1-potential(ri)), ti, 0., 0., 0.)
    rows = []
    for i in range(steps+1):
        v = T*i/steps
        if i % (steps//samples) == 0:
            r,w,t,tau,energy,loss = state
            shell = station(v,delta)
            F = potential(r)-2*shell["m"]/r
            rows.append(dict(delta_M=delta, v=v, delay=delay, tau_station=tau,
                             **shell, t=t, R=r, F=F, W=w, U=(F/w-w)/2,
                             Gamma=(F/w+w)/2, Gamma_loss=loss, E_dust=energy,
                             flux_dust=shell["dm_dv"]/(4*pi*r*r*w*w)))
        if i < steps:
            state = rk(rhs, v, state, T/steps)
    return rows


if __name__ == "__main__":
    cases = [trace(delta) for delta in (0., DELTA/10, DELTA)]
    save("station.csv", [row for case in cases for row in case])
    for case in cases:
        print(case[-1], "min(p/σ)", min(r["p_over_sigma"] for r in case))
