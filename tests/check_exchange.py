"""Internal checks for C3-C9, J5-J10 and the critical powers in E1-E3.
Numerical controls cannot validate the global construction of the seed.
"""
import csv
import math
from pathlib import Path
import numpy as np
import sympy as sp

ROOT = Path(__file__).resolve().parents[1]


def curvature():
    x, y, z = q = sp.symbols("x y z")
    b = sp.Function("b")(x)
    h = sp.Matrix([[1+b*b*y*y, 0, b*y], [0, 1, 0], [b*y, 0, 1]])
    assert h.det().simplify() == 1
    inv = h.inv()
    I = range(3)
    G = {(i, j, k): sp.simplify(sum(
        inv[i, a]*(sp.diff(h[a,j], q[k])+sp.diff(h[a,k], q[j])-sp.diff(h[j,k], q[a]))/2
        for a in I)) for i in I for j in I for k in I}
    def ric(i, j):
        return sum(sp.diff(G[k,i,j], q[k])-sp.diff(G[k,i,k], q[j]) +
                   sum(G[k,k,l]*G[l,i,j]-G[k,j,l]*G[l,i,k] for l in I) for k in I)
    assert sp.simplify(sum(inv[i,j]*ric(i,j) for i in I for j in I)+b*b/2) == 0
    ux, uy, uz, k = sp.symbols("ux uy uz k")
    v = (ux, uy, uz)
    acc = [sp.simplify(-sum(G[i,j,l]*v[j]*v[l] for j in I for l in I).subs(uz,k-b*y*ux))
           for i in I]
    assert sp.simplify(acc[0]+k*b*uy) == sp.simplify(acc[1]-k*b*ux) == 0
    assert sp.simplify(acc[2]+sp.diff(b,x)*y*ux**2+b*uy*ux+b*y*acc[0]) == 0


def geodesic(m, sign, T, steps):
    a = math.sqrt(.5)
    def rhs(x, y, p, w):
        t = x*(1-x)
        b = m*math.exp(4-1/t)*(1-2*x)/t**2 if t > 1.e-7 else 0.
        return p, w, -sign*a*b*w, sign*a*b*p
    def add(z, v, h):
        return tuple(x+y*h for x,y in zip(z,v))
    z = (0.,0.,a,0.)
    h = T/steps
    err = peak = 0.
    for _ in range(steps):
        b = rhs(*z)
        c = rhs(*add(z,b,h/2))
        d = rhs(*add(z,c,h/2))
        e = rhs(*add(z,d,h))
        z = add(z, [i+2*j+2*l+p for i,j,l,p in zip(b,c,d,e)], h/6)
        err = max(err, abs(z[2]**2+z[3]**2-.5))
        peak = max(peak, z[3]**2)
    return z, err, peak


def checks():
    with (ROOT/"data/exchange.csv").open(encoding="utf-8") as f:
        rows = list(csv.DictReader(f))
    assert len(rows) == 13
    worst = 0
    for row in rows:
        m, D, share, T, d, price = [float(v) for v in list(row.values())[:6]]
        assert share+1e-14 >= D**2/(2*(1+D**2))
        assert abs(price-math.sqrt(2-2*math.sqrt(1-d*d))) < 1.e-14
        for sign in [-1, 1]:
            (x,y,p,w),err,peak = geodesic(m, sign, T, 2048)
            worst = max(worst, abs(x-1), abs(y-sign*D), abs(w), err, abs(peak-share))
        if m:
            lam = float(row["tail_fraction_lambda"])
            assert abs(float(row["variation_power"])-lam+.5) < 1.e-14
            assert abs(float(row["ratio_power"])-lam+.75) < 1.e-14
    assert worst < 5.e-10, worst
    print("C4, C5: 26 signed RK4 trajectories, max absolute error", worst)
    rho = .5
    assert 2*(2+rho-2*rho*rho+2*rho*math.log(rho)) > 4*rho*rho*(1/rho-.5)
    # C9, independent midpoint quadrature of the Lipschitz envelope.
    u = (np.arange(100000)+.5)/100000
    for j in (.01, .5, 1.6, 2, 2.4, 5):
        for m in (.1, .7, .95):
            w = np.minimum(j*np.minimum(u,1-u),m)
            t = min(j/2,m)
            exact = 2*(1-math.sqrt(1-t*t))/j+(1-2*t/j)*t/math.sqrt(1-t*t)
            assert abs(np.mean(w/np.sqrt(1-w*w))-exact) < 2e-8
    # J7: random rotations, nonuniform weights, arbitrary signs.
    rng = np.random.default_rng(7025)
    g = lambda d: np.sqrt(2-2*np.sqrt(1-d*d))
    for _ in range(1000):
        f = rng.normal(size=64)
        b = rng.uniform(-math.pi,math.pi,size=64)
        y = f*np.sin(b)
        F = np.sum(abs(f))
        assert F*g(abs(y.sum())/F) <= np.hypot(y,f*(np.cos(b)-1)).sum()+1e-12
    # J9 and J10 on smooth, exactly returning boundary data, including d=1.
    f = 3*np.sin(4*np.pi*u)
    F = np.mean(abs(f))
    for d in (.25,.5,.8,1.):
        t = np.tanh(f/1.e-4)
        x,y = f*np.sqrt(1-(d*t)**2),d*f*t
        assert np.max(abs(x*x+y*y-f*f)) < 2e-14
        assert abs(y.mean()-d*F)<2e-8
        assert abs(np.hypot(x-f,y).mean()-F*g(d))<2e-8
    # Check c0 by solving the Kottler cubic, independently of its expansion.
    for n in [100,1000,10000]:
        from mpmath import mp
        with mp.workdps(45):
            eps = mp.mpf(3)/n**2
            poly = lambda z: 3*z-2-(1-eps)*z**3
            r = mp.findroot(poly,(1-mp.mpf(2)/n,1))
            assert r<1
            c = 1-(1-eps)*r*r
            assert abs(n*c-2)<5/n
            assert abs((n*c)**mp.mpf('.25')-2**.25)<1/n
    print("C3, C7, C9, J7-J10, E1-E3: symbolic curvature, bounds and critical scales OK")



def cosmic():
    # B1-B4. The limiting radius uses the geometric kernel in cosmic-edge (19).
    H = 1/math.sqrt(216)
    r = math.tanh((math.atanh(6*H)-math.atanh(3*H))/2)/H
    assert 1.657 < r < 1.658 and 1-2/r-H**2*r*r < 0
    x, y = sp.symbols("x y", positive=True)
    P = sp.integrate(y**6*(x-y)**2/2,(y,0,x))
    L = sp.integrate(y**6*(x-y)**3/6,(y,0,x))
    term = 4*(x*P-5*L/2)/(216*864)
    assert sp.simplify(term-x**10/31352832)==0
    # B5. Write t = 1/(1/X+z) for width one. Evaluate log |Y| without underflow.
    import mpmath as mp
    with mp.workdps(45):
        m = mp.mpf('.5')
        errors = []
        for p in (1,2,3,4,5):
            X = mp.mpf(10)**(-p)
            def integrand(z):
                t = 1/(1/X+z)
                val = m*mp.exp(4-z-1/(1-t))
                return val*(t/X)**2 / mp.sqrt(1-(val*mp.exp(-1/X))**2)
            logY = -1/X+2*mp.log(X)+mp.log(mp.quad(integrand, [0,1,10,mp.inf]))
            errors.append(abs(X*logY+1))
        assert all(b<a for a,b in zip(errors,errors[1:])) and errors[-1]<.00025
    print("B1-B5: r =", round(r,8), "edge response coefficient 1/31352832, log limit OK")


if __name__ == "__main__":
    curvature()
    checks()
    cosmic()
