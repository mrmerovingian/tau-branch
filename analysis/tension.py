"""Dimensionless spherical comparison. No numerical evolution of the full spacetime."""
from pathlib import Path
from math import atan, cos, exp, pi, sin, sqrt, tan
import csv
import json

import mpmath as mp
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
R = 216 / (66 + 6*sqrt(115))
LAMBDA = R*R/72
A = 2/R
BETA = 1/20
ALPHA = BETA**2/10
C = (1-BETA**2)*(1+ALPHA**2)
READ = .882


def zero(fn, lo, hi):
    for _ in range(66):
        mid = (lo+hi)/2
        if fn(mid) > 0:
            lo = mid
        else:
            hi = mid
    return (lo+hi)/2


def optimum(mu, a=A, lam=LAMBDA):
    h = lambda x: 1-lam*x*x
    b = lambda x: a-x+lam*x**3/3
    star = zero(lambda x: 2*(1-x)*h(x)-b(x), 0., 1.)
    low = (sqrt(2)-sqrt(2-a))**2
    high = 2*h(star)
    g = min(mu, high)
    if g <= low:
        z, c = 0., (a+g)**2/(4*g)
    else:
        z = zero(lambda x: 2*sqrt(g*2*h(x))-g-a-x+5*lam*x**3/3, 0., star)
        c = 2*h(z)
    j = 4/3*sqrt(g)*c**1.5-z*c*c-g*g/3
    return (mu, z, c, sqrt(g/c), j, low, high, high**2*(1-star))


def step(t):
    if t <= 0:
        return 0.
    if t >= 1:
        return 1.
    a, b = exp(-1/t), exp(-1/(1-t))
    return a/(a+b)


def angles():
    with mp.workdps(40):
        b = mp.mpf(1)/20
        a = b*b/10
        fun = lambda v: mp.sqrt((mp.cos(v)**2+a*a)/(mp.cos(v)**2+(a*b)**2))
        i = mp.quad(fun, [0, mp.pi/4])
        j = mp.quad(fun, [mp.pi/4, mp.pi/2-mp.mpf('.001'), mp.pi/2])
    return float(i), float(j)


def rk4(t, a, h, rhs):
    k = rhs(t,a)
    l = rhs(t+h/2,a+h*k/2)
    m = rhs(t+h/2,a+h*l/2)
    n = rhs(t+h,a+h*m)
    return a+h*(k+2*l+2*m+n)/6


def kb(q):
    b = BETA**2+C*q*q/(q*q+ALPHA**2)
    return 1-C*ALPHA**2*q*q/(b*(q*q+ALPHA**2)**2)


def stage(xi, qb):
    return kb(qb)*(1-step(xi/.01))-1.85*step(xi/.01)


def earlier(xi, y):
    q,z,qb,zb,clock = y
    return np.array([q*tan(z), -stage(xi,qb), qb*tan(zb), -kb(qb), 1/q])


def motion(eta, y):
    q,z,clock = y
    return np.array([-q*tan(z), kb(q), 1/q])


def initial():
    qi = 1/sqrt(2)
    zi = -atan(sqrt((1+2*BETA**2*ALPHA**2)/(1+2*ALPHA**2)))
    return np.array([qi,zi,qi,zi,0.])


def background(n):
    h = .01/n
    y = initial()
    rows = []
    for i in range(15*n//2+1):
        xi = i*h
        q,z,qb,_,clock = y
        rows.append((q,z,(1-step(1+stage(xi,qb)))/cos(z)**2,clock))
        y = rk4(xi,y,h,earlier)
    return np.array(rows)


def late(dt, n):
    # Step from eta_i through the minimum in a non-singular variable.
    q,z,*_ = initial()
    y = np.array([q,z,0.])
    for i in range(n):
        y = rk4(i*dt/n, y, dt/n, motion)
    return y


def wave(n, early, times, bg):
    # Y_tt - Y_xx + P(t)Y = 0, t in [0,xi0]. For later t the equation
    # is free up to readout. Only a short strip intersects the integral.
    m = 15*n//2 if early else n
    h = .01/n
    q0 = bg[m,0]
    p = bg[m::-1,2]
    left = int(round(min(times)/h))-2*m-6
    right = int(round(max(times)/h))+2*m+6
    x = h*np.arange(left,right+1)
    idx = np.rint(times/h).astype(int)-left
    assert max(abs(x[idx]-times)) < 1e-12
    f = np.array([step((.005-abs(v-.88))/.002) for v in x])
    v = np.sin(x)*f/q0**2
    old, cur = np.zeros_like(x), h*v
    loss = np.zeros(len(times))
    for i in range(1,m+1):
        loss += h*(.5 if i == m else 1)*p[i]*cur[idx-i]
        nxt = np.zeros_like(x)
        nxt[1:-1] = cur[2:]+cur[:-2]-old[1:-1]-h*h*p[i]*cur[1:-1]
        old, cur = cur, nxt
    return v[idx], loss


def csvfile(name, header, rows):
    with (ROOT/'data'/('tension-'+name+'.csv')).open('w',newline='',encoding='utf-8') as out:
        w = csv.writer(out,lineterminator='\n')
        w.writerow(header.split())
        for row in rows:
            w.writerow([format(v,'.15g') for v in row])


def main():
    low,high = optimum(1)[5:7]
    csvfile('mass','mu z c u J_inf mu_0 mu_1 J_star',
            [optimum(mu) for mu in sorted([i/100 for i in range(1,221)]+[low,high])])
    i,j = angles()
    results = []
    profiles = []
    data = []
    for n in (50,100,200,400):
        bg = background(n)
        for early in [True, False]:
            xi = .075 if early else .01
            start = 15*n//2 if early else n
            q0,z0,_,clock = bg[start]
            t = READ-xi
            q,z,tau = late(t,n*4)
            free,loss = wave(n,early,np.array([READ]),bg)
            results.append((xi,n,i,j,q0,z0,i+xi,t-i,clock+tau,q,q*tan(z),
                            free[0]*q,loss[0]*q,(free[0]-loss[0])*q))
            if n != 400:
                continue
            print('xi, n, I, J0, initial q, Z, bounce, eta_R, tau_R, q_R, H_R, free, loss, gain')
            print([float(x) for x in results[-1]])
            times = np.arange(8700,8951)/10000
            free,loss = wave(n,early,times,bg)
            trace = []
            y = late(times[0]-xi,4*n)
            for time,fr,corr in zip(times,free,loss):
                profiles.append((xi,time,time-i-xi,y[2]+clock,fr*y[0],corr*y[0],(fr-corr)*y[0]))
                trace.append(round(float((fr-corr)*y[0]),10))
                y = rk4(time-i-xi,y,.0001,motion)
            # Track the ray from the central label of the initial band.
            path = []
            y = initial()[:3].copy()
            y[2] = 0.
            for k in range(883):
                time = k/1000
                if time <= xi:
                    q,z,_,_ = bg[round((xi-time)*100*n)]
                else:
                    y = rk4(time-xi-.001,y,.001,motion)
                    q,z = y[:2]
                chi = max(0.,.88-time)
                nr = sin(chi)*tan(z)
                path.append([round(float(v),10) for v in [q,z,nr+cos(chi),nr-cos(chi)]])
            data.append(dict(trace=trace, path=path, bounce=round(i+xi,11),
                             tau=round(clock+tau,11), gain=round(results[-1][-1],10)))
    csvfile('signal','xi_start n I J0 q_start Z_start t_min eta_read tau_read q_read H_read free loss gain',results)
    csvfile('trace','xi_start elapsed_conformal eta proper_time free loss gain',profiles)
    body = 'window.tension75 = '+json.dumps(data,separators=(',',':'))+';\n'
    (ROOT/'assets/tension-data.js').write_text(body,encoding='utf-8')


if __name__ == '__main__':
    main()
