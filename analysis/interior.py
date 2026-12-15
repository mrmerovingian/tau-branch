"""Finite curvature optimum and nonlinear evolution inside a trapped cylinder."""
import csv
import json
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
LIMITS = (2, 10, 100, 1000, 10**6, 10**12)
LAMBDAS = (0., .5, 1.)


def rk4(f, t, y, h):
    k1 = f(t, y)
    k2 = f(t+h/2, y+h*k1/2)
    k3 = f(t+h/2, y+h*k2/2)
    k4 = f(t+h, y+h*k3)
    return y+h*(k1+2*k2+2*k3+k4)/6


def arc(lam, factor, b, steps):
    """r0=A0=1. Integrate in log(K/K0), not in coordinate time."""
    lam, factor, b = np.broadcast_arrays(lam, factor, b)
    h = np.log(factor)/steps

    def flow(k, state):
        t, p, length = state
        K = 2*np.exp(k)
        r = np.exp(-t)
        u = 1/(K*r*r-1)  # r/A
        d = u*(1-lam*r*r)
        speed = K/(3*K-lam + p*p/(2*r*r*u))
        return np.array([speed, -d*p*speed, p*speed])

    y = np.array([0*b, b, 0*b])
    for i in range(steps):
        y = rk4(flow, i*h, y, h)
    t, p, length = y
    k = 2*factor
    return t, p, length, p*p/2-(3*k-lam)/(k-np.exp(2*t))


def optimize(steps=384):
    lam, factor = np.meshgrid(LAMBDAS, LIMITS, indexing="ij")
    low = np.zeros_like(lam)
    high = low+10
    assert (arc(lam, factor, high, steps)[-1] > 0).all()
    for _ in range(49):
        mid = (low+high)/2
        above = arc(lam, factor, mid, steps)[-1] > 0
        low, high = np.where(above, low, mid), np.where(above, mid, high)
    b = (low+high)/2
    t, p, length, residual = arc(lam, factor, b, steps)
    return np.stack((lam, factor, b, t, p, length, residual), -1).reshape(-1, 7)


def cylinder(n, sign=1):
    """Two fields, periodic length 8. Evolve ln A, ln B, Phi, Y, W."""
    x = np.arange(n)*8/n-4
    freq = 2j*np.pi*np.fft.rfftfreq(n, d=8/n)
    freq[-1] = 0
    def dx(a):
        return np.fft.irfft(np.fft.rfft(a)*freq, n=n)

    y = np.zeros((8,n))
    y[4] = .7*np.sin(np.pi*x/4)
    y[5] = sign*1.2*np.maximum(0,np.cos(np.pi*x/4))**8

    def rhs(t,y):
        r = np.exp(-t)
        d = r*(1-r*r/2)*np.exp(-y[0])
        c = r*r*np.exp(-y[1])
        z = np.empty_like(y)
        z[0] = d+.5*np.sum(y[4:]**2, axis=0)
        z[1] = d
        z[2:4] = y[4:6]
        z[4:6] = -d*y[4:6]-c*dx(y[6:8])
        z[6:8] = -(2+d)*y[6:8]-c*dx(y[4:6])
        return z

    h = 4/n
    states, rows = [], []
    j = n//2
    for step in range(3*n+1):
        t = step*h
        if step % (n//16) == 0:
            c = np.exp(-2*t-y[1])
            err_a = dx(y[0])-np.sum(y[4:6]*dx(y[2:4]),axis=0)
            err_w = y[6:8]+c*dx(y[2:4])
            rows.append([n, sign, t, y[3,j], y[5,j], y[0,j],
                         np.max(abs(err_a)), np.max(abs(err_w))])
            states.append(y.copy())
        if step < 3*n:
            y = rk4(rhs, t, y, h)
    return np.array(states), rows


def table(name,header,rows):
    with (ROOT/'data'/name).open('w',newline='',encoding='utf-8') as f:
        w = csv.writer(f,lineterminator='\n')
        w.writerow(header.split())
        w.writerows(rows)


def main():
    optimum = optimize(768)
    table('interior-optimum.csv', 'Lambda K_ratio b T p_final L residual', optimum)
    lam,k,b = optimum[:,:3].T[:, :, None]
    values = np.arange(81)/10
    t,_,length,_ = arc(lam,k,values[None,:],768)
    opt = []
    for i,row in enumerate(optimum):
        opt.append(dict(lam=row[0], k=row[1], b=row[2], T=row[3], L=row[5],
                        times=t[i].round(9).tolist(), lengths=length[i].round(9).tolist()))
    runs = []
    for n in [64,128,256,512]:
        for sign in [-1,1]:
            states, rows = cylinder(n,sign)
            runs.extend(rows)
    table('interior-flow.csv', 'N sign t chi Y_chi log_A momentum_error W_error', runs)
    fields = np.stack([states[:,i,::4] for i in (3,5,0)],axis=1)
    data = dict(opt=opt, flow=fields.round(9).tolist())
    (ROOT/'assets/interior-data.js').write_text(
        'window.interior56='+json.dumps(data, separators=(',',':'), allow_nan=False)+';\n',
        encoding='utf-8')
    print(optimum[:, :6], rows[-1])


if __name__ == '__main__':
    main()
