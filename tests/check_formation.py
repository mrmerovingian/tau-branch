"""Independent quadratures, symbolic propagation and checks of the saved runs.

Run from the extraction root with Python 3, NumPy and SymPy.  No simulation
code is called. The outward-rounded split test is tests/certify_split.py.
"""
import csv
from math import isclose, log, pi, sqrt
from pathlib import Path
import sys

import numpy as np
import sympy as sp

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "analysis"))
from formation_samples import script


def calculus():
    r, m, n, b, p, q, H = sp.symbols('r m nu kappa p q H', nonzero=True)
    F = 1-2*m/r
    mv = q*q/(4*b)
    mu = F*p*p/(4*n)
    # m_uv is evaluated without assuming the secondary constraint H=0.
    def diff(expression, rules):
        return sum(sp.diff(expression, a)*v for a, v in rules.items())
    du = {r:n, m:mu, b:b*p*p/(2*r*n), q:-b*F*p/r}
    dv = {r:b*F, n:2*n*b*m/r**2, m:mv+H, p:-n*q/r}
    assert sp.simplify(diff(b*F, du) - dv[n]) == 0
    assert sp.simplify(diff(mu,dv)-diff(mv,du)+p**2*H/(2*r*n)) == 0
    f = -r**-2 + sp.Rational(1,36)
    h = sp.diff(f,r)-f/r
    j = sp.integrate((1-2/r)*h*h/4, (r,2,6))
    assert j == sp.Rational(113,58320)
    assert sp.integrate(-f/r**3,(r,2,6)) == sp.Rational(1,81)
    # Change of variable for (21), including the boundary term.
    assert sp.simplify((1-2/r)*h*h - (1-2/r)*sp.diff(f,r)**2
                       -2*f*f/r**3+sp.diff((1-2/r)*f*f/r,r)) == 0
    # Analytic enclosure (22), without trusting any numerical evolution.
    early = sp.integrate((1-r/8)**2/(2*81**2), (r,0,8))
    assert early/j == sp.Rational(320,3051)
    assert 1-early/j < sp.Rational(8952,10000)
    lapse = 1-2/r
    gradient = 2*lapse/r**3+f/r**2
    lower = sp.integrate(gradient**2/(4*lapse), (r,sp.Rational(5,2),6))
    base = sp.Rational(22023869,13996800000)
    assert sp.expand_log(lower+base-sp.log(sp.Rational(10,3))/648).simplify() == 0
    log_lb = 2*sum(sp.Rational(7,13)**i/i for i in range(1,14,2))
    assert (log_lb/648-base)/j > sp.Rational(1468,10000)
    return float(j)


def moments(a):
    # Nested Gauss quadrature, independent of Fourier series and evolution grids.
    nodes, weights = np.polynomial.legendre.leggauss(48)
    nodes, weights = (nodes+1)/2, weights/2
    dg = 189*pi*pi/256
    norm = sqrt(3*log(1.5)/dg)
    def density(x, second):
        y = x[..., None]*nodes
        trig = np.sin(pi*y)
        cumulative = x*((6*pi*trig**5*np.cos(pi*y))**2 @ weights)/dg
        z = a+(1-a)*cumulative if second else a*cumulative
        sign = -sqrt(1-a) if second else sqrt(a)
        return .75*sign*norm*np.sin(pi*x)**6*np.expm1(log(1.5)*z)
    def integral_above(x, second):
        vals = density(x[...,None]+(1-x[...,None])*nodes,second)
        return (1-x)*(vals @ weights)
    c2 = density(nodes,True) @ weights
    c = density(nodes,False) @ weights+c2
    b1 = integral_above(nodes,False)+c2
    b2 = integral_above(nodes,True)
    return c, ((b1**2+b2**2) @ weights)/(6*6**6)


def table(name):
    with (ROOT/'data'/name).open(encoding='ascii') as stream:
        return [{k:float(v) for k,v in row.items()} for row in csv.DictReader(stream)]


def check_pulse(j):
    rows = table('pulse-collapse.csv')
    assert len(rows) == 20
    for a, power in [(.5,3),(.8500843280953336,4)]:
        c, k = moments(a)
        assert (abs(c+.01685678892813)<1.e-12 if power == 3 else abs(c)<1.e-14)
        assert k>0
        group = [x for x in rows if x['a']==a]
        assert [x['k'] for x in group] == [3,4,5,6,7,8,9,10,12,14]
        for x in group:
            w = 2**-x['k']
            assert x['w']==w and abs(x['beta']-1)<.02*w
            assert x['Fstar']<-.30048 and x['absphi_star']>0 and x['Fmin']<0
            assert isclose(x['dm_inner']+x['dm_layer'],x['dm'],rel_tol=2e-10)
            assert x['dm_layer']>0 and x['dm_inner']>0
            assert abs(x['ra'] - 2*(1-x['dm']))<2.e-14
            assert x['ra']-1.e-13 <= x['rmax'] <= 6+w and abs(x['phi3'])<=x['maxphi']
            assert x['residual']<1.5e-13 and abs(x['d_Fstar'])<2.1e-11
            assert abs(x['d_dm'])<6.4e-10*x['dm']
            assert abs(x['d_maxphi'])<2.6e-6*x['maxphi']
            assert isclose(x['dm_scaled'], x['dm']/w**power, rel_tol=1e-13)
        last = group[-1]
        assert isclose(last['dm_layer']/last['w']**4,k,rel_tol=.0001)
        assert isclose(last['dm_scaled'], j*c*c if power==3 else k,rel_tol=.0002)
        def slope(field):
            return log(group[-2][field]/last[field])/log(4)
        assert abs(slope('dm')-power)<.001
        assert abs(slope('dm_inner')-(2*power-3))<.001
        assert abs(slope('maxphi')-(power-1.5))<.001
        assert abs(slope('absphi_star')-.5)<.001
        print(f'a={a}, C={c:.10g}, K={k:.12g}, slopes: {slope("dm"):.6f}, {slope("maxphi"):.6f}')


def check_flux(j):
    rows = table('formation-flux.csv')
    assert len(rows)==36
    runs = []
    for n in [8,16,32,64]:
        selected = [x for x in rows if x['n']==n]
        assert [x['s'] for x in selected]==[0,4,8,16,32,64,128,256,512]
        assert abs(selected[0]['dpsi_h']-1/81)<1.e-9
        for x in selected:
            assert x['ds']==4/n and x['dy']==1/n and x['tail']>0
            assert abs(x['q']+x['j_minus_q']-j)<1.e-16
            assert abs(x['remaining']+x['q']-j-x['defect'])<1.e-16
            assert 0 < x['cut'] < x['ymax']
            assert abs(x['defect'])<1.e-10*(8/n)**4+2.e-16
            assert x['q']<=selected[-1]['q']<=x['q']+x['tail']+2e-11
        runs.append([x['q'] for x in selected])
    assert np.all(np.diff(runs,axis=1)>0)
    gaps = np.max(np.abs(np.diff(runs,axis=0)),axis=1)
    assert np.all(gaps[:-1]>12*gaps[1:]) and gaps[-1]<3.1e-14
    assert rows[-1]['tail']<9e-12 and abs(rows[-1]['defect'])<1.3e-15
    assert .64530<runs[-1][-1]/j<.64532
    print('Q/J:', runs[-1][-1]/j, 'max refinement differences:', gaps)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run without -O')
    J = calculus()
    check_pulse(J)
    check_flux(J)
    assert script() == (ROOT/'assets'/'formation-data.js').read_text(encoding='ascii')
    print('OK: evolution identities, independent coefficients, 20 pulse runs, 36 flux slices, offline data')
