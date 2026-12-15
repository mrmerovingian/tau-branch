"""Limiting backscatter of a compact outgoing shell. NumPy, no external data."""
from pathlib import Path
from math import pi, comb, sqrt, erf
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
E = 189*pi*pi/1024
F4 = comb(24,12)/4**12


def nodes(order, a, b):
    z,w = np.polynomial.legendre.leggauss(order)
    return (a+b)/2+(b-a)*z/2, w*((b-a)/2)


def prepare(order):
    t,w = nodes(order,1,2)
    f = np.sin(pi*(t-1))**6
    # Integral of f'^2 from 1 to t, independently on each interval.
    z,wt = nodes(order,0,1)
    arg = (t-1)[:,None]*z[None,:]*pi
    part = (t-1)*(((6*pi*np.sin(arg)**5*np.cos(arg))**2)@wt)

    def kernel(x):
        X = t+np.asarray(x)[...,None]/2
        m = .5+.25*(part-f*f/X)
        return ((m*f)/X**3)@w

    def primitive(x):
        X = t+np.asarray(x)[...,None]/2
        return ((.5+.25*part)*f*(t**(-2)-X**(-2))
                - f**3/6*(t**(-3)-X**(-3)))@w
    return kernel,primitive


def compute(order):
    H,L = prepare(order)
    z,w = nodes(order,0,1)
    s,ws = nodes(order,0,5)
    a,wa = nodes(order,1,1.5)
    tail = .5*(w@(H(z/(1-z))**2/(1-z)**2))
    mass5 = .5*(ws@((H(s)-L(s)/(s+2))**2))
    alt5 = .5*((ws@H(s)**2)-L(5)**2/7)
    assert abs(alt5-mass5)<3e-14
    return [float(v) for v in (E, .5+E, F4, 4*sqrt(2*F4/3), H(0), L(1), L(5),
                               mass5, tail, wa@(L(a)**2))]


if __name__=='__main__':
    import csv
    values=compute(128)
    np.testing.assert_allclose(values,compute(64),rtol=3e-13,atol=3e-16)
    header='E M_inf F4 J_coeff H_0 L_1 L_5 mass_5 mass_inf inner_1'.split()
    print(dict(zip(header,values)))
    with (ROOT/'data/silent-limits.csv').open('w',newline='') as f:
        writer = csv.writer(f,lineterminator='\n')
        writer.writerow(header)
        writer.writerow(values)
