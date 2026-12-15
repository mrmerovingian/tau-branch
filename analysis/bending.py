"""Nonlinear initial constraints. Solve the two endpoint conditions on one period."""
import csv
import json
from pathlib import Path

import numpy as np
from finite import smooth, bump, profiles

ROOT = Path(__file__).resolve().parents[1]
A0, EPS, R0 = .035, .006, 1.2
HEADER = ("branch,n,lambda,steps,iterations,Dplus,Dminus,seam_scaled,min_nA,min_nB,"
          "n2_dr,energy_mean,mean_F,density_max_sampled,Hplus_max_sampled,"
          "Hminus_max_sampled,Hscaled,energy_scaled,Fscaled").split(",")


def primitive(q):
    """Integrate the quadratic interpolant over pairs of panels, also at midpoints."""
    y = np.zeros_like(q)
    l, m, r = q[:-2:2], q[1::2], q[2::2]
    step = 1/(len(y)-1)
    y[2::2] = np.cumsum((l+4*m+r)*(step/3))
    y[1::2] = y[:-2:2]+(5*l+8*m-r)*(step/12)
    return y


def smoothprime(t):
    u = np.clip(t,1e-12,1-1e-12)
    return smooth(u)*smooth(1-u)*(1/u**2+1/(1-u)**2)


def gp(y):
    def deriv(a,b):
        s,t = (y-a)/.04,(b-y)/.04
        return (smoothprime(s)*smooth(t)-smooth(s)*smoothprime(t))/.04
    return deriv(.26,.44)-deriv(.06,.24)


def ingredients(n, lam, steps):
    g, _, _, h, plus, minus = profiles(steps//2)
    eta = lam/n
    norm = np.hypot(eta,g)
    slope = g/norm
    # Evaluate small Jacobians as products to avoid 1 minus a number near 1.
    small = eta**2/(norm*(norm+np.abs(g)))
    L = np.where(g > 0, small, 1-slope)
    J = np.where(g < 0, small, 1+slope)
    delta = eta**2/(np.hypot(1,eta)*(np.hypot(1,eta)+1))
    base = n**-4+eta*h*h
    return slope,L,J,base,delta*plus,delta*minus


def solve(n, lam, steps):
    if steps%4 or steps<100:
        raise ValueError('Use a positive multiple of four >= 100')
    slope,L,J,base,up,down = ingredients(n,lam,steps)
    om = np.exp(-EPS*primitive(slope))
    assert abs(om[-1]-1)<1e-12
    # Unknowns a=nA, b=nB, dr=n²(r-r0). Picard iteration on the whole cell.
    a,b,dr = (np.full(steps+1,z) for z in (A0,A0,0.0))
    for iteration in range(1,25):
        r = R0+dr/n**2
        C = (om*om-a*b/n**2)/(2*r)
        def coeffs(x,v):
            return [primitive(p/(r*v))[-1] for p in (up,down)]+[primitive(x-base/(r*v))[-1]]
        mat = np.array([coeffs(L*a+J*C,L), coeffs(-J*b+L*C,J)])
        dp,dm = np.linalg.solve(mat[:,:2],mat[:,2])
        f2 = base+up*dp+down*dm
        new_a = A0+EPS*primitive(L*a+J*C-f2/(r*L))
        new_b = A0+EPS*primitive(-J*b+L*C-f2/(r*J))
        new_dr = .5*EPS*primitive(L*a+J*b)
        residual = max(abs(new_a-a).max(),abs(new_b-b).max(),abs(new_dr-dr).max())
        a,b,dr = new_a,new_b,new_dr
        if residual < 3e-15:
            break
    else:
        raise ArithmeticError('Picard iteration failed')
    assert min(dp,dm)>.25 and max(dp,dm)<.75
    eta = lam/n
    g = profiles(steps//2)[0]
    Hscaled = (gp(np.linspace(0,1,steps+1))/EPS-np.hypot(eta,g))/om
    H = Hscaled*n**2/lam
    density = 2*f2/((R0+dr/n**2)*om)**2/(L*J)
    energy = primitive(f2/(om*np.sqrt(L*J)))[-1]
    flux = primitive(np.sqrt(f2))[-1]
    row = [n,lam,steps,iteration,dp,dm,max(abs(a[-1]-A0),abs(b[-1]-A0)),
           a.min(),b.min(),dr[-1],energy,flux,density.max(),H.max(),-H.min(),
           np.abs(Hscaled).max(),energy/eta,flux/np.sqrt(eta)]
    return row, np.stack((a,b,Hscaled,density))


def series(steps=8000):
    for branch in (0,1,2):
        for i in range(6,13):
            n = 2**i
            lam = (.5, 2/np.sqrt(n), n/512)[branch]
            row,trace = solve(n,lam,steps)
            yield [branch,*row],trace


def export():
    records = list(series())
    with (ROOT/'data/bending.csv').open('w',newline='') as f:
        out = csv.writer(f,lineterminator='\n')
        out.writerow(HEADER)
        for row,_ in records:
            out.writerow([format(x,'.16g') for x in row])
    rows = [[float(format(x,'.12g')) for x in row] for row,_ in records]
    traces = [(q[:,::20].round(8)).tolist() for _,q in records]
    payload = json.dumps([rows,traces],allow_nan=False,separators=(',',':'))
    (ROOT/'assets/bending-data.js').write_text('window.bending61='+payload+';\n')
    print(len(rows), 'return problems solved')


if __name__=='__main__':
    export()
