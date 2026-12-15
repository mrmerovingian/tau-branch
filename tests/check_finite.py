"""Symbolic checks of the identities and a three-grid test for one period."""
import csv
import math
import sys
from pathlib import Path
import numpy as np
import sympy as s

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/'analysis'))
from finite import D, RHO, S, HEADER, series, render


def zero(expr):
    assert s.simplify(expr) == 0, expr


def identities():
    r, ru, rv, ruu, su, fu, fv, om = s.symbols('r ru rv ruu su fu fv om', positive=True)
    # Here om = exp(2 sigma). Check propagation of the u constraint, then u <-> v.
    ruv = -ru*rv/r-om/(4*r)
    suv = ru*rv/r**2 + om/(4*r**2)-fu*fv/2
    fuv = -(ru*fv+rv*fu)/r
    def derive(expr, table):
        return sum(s.diff(expr, key)*val for key,val in table.items())
    ruuv = derive(ruv, {r:ru, ru:ruu, rv:ruv, om:2*om*su})
    zero(derive(r*(ruu-2*su*ru+r*fu**2/2), {r:rv, ru:ruv, su:suv, ruu:ruuv, fu:fuv}))
    zero(2*ru*rv+2*r*ruv+om/2)
    zero(ru*fv+r*fuv+rv*fu)
    A, B, n, L, J, F = s.symbols('A B n L J F', positive=True)
    C = (om-A*B)/(2*r)
    Ap = n*L*A+J*C-F**2/(r*L)
    Bp = -n*J*B+L*C-F**2/(r*J)
    rp = (L*A+J*B)/2
    m = r*(1-A*B/om)/2
    # Momentum and Hamiltonian constraints on a nonuniform tilted graph.
    w = s.symbols('w')
    derivatives = {A:Ap, B:Bp, r:rp, om:-n*(J-L)*om, L:-w, J:w}
    density = 2*F**2/(om*r*r*L*J)
    zero(derive(m, derivatives)-rp*r*r*density/2)
    U = (J*B-L*A)/(2*s.sqrt(om*J*L))
    H = (w/(L*J)-n)/s.sqrt(om*J*L)
    zero((derive(U, derivatives)-rp*H).subs(J,2-L))
    zero((rp/s.sqrt(om*L*J))**2-U**2-A*B/om)
    # Tidal identity using the covariant Hessian of r on a radial geodesic.
    du = s.symbols('du',positive=True)
    dv = 1/(om*du)
    perp = (du**2*fu**2+dv**2*fv**2)/2-2*du*dv*ruv/r
    zero(perp-(1+4*ru*rv/om)/(2*r*r)-((du*fu+dv*fv)**2+(-du*fu+dv*fv)**2)/4)
    t, s0, c = s.symbols('t S c',positive=True)
    z = c*s.sqrt(s0/(s0-t/n))/s.sqrt(2*n)
    corr = -c*c*n*(s0*s.log(s0/(s0-t/n))-t/n)
    zero(s.diff(z,t)/2-z/(4*n*(s0-t/n)))
    zero(s.diff(corr,t,2)+2*z*z/(s0-t/n))
    zero(corr.subs(t,0))
    zero(s.diff(corr,t).subs(t,0))


def grids():
    traces = []
    tables = [np.array(list(series(k, traces if k==4000 else None))) for k in (2000,4000,8000)]
    a,b,z = tables
    with (ROOT/'data/finite-cell.csv').open() as f:
        reader = csv.reader(f)
        assert next(reader) == HEADER
        data = np.array(list(reader),float)
    assert (ROOT/'assets/finite-data.js').read_text() == render(data,traces)
    assert np.shape(traces)==(23,501)
    assert data.shape == (22,16)
    np.testing.assert_allclose(data,b,rtol=1e-11,atol=3e-14)
    for tab in tables:
        assert np.all(tab[:,4:6]>.18)
        assert np.all(tab[:,8]<6)
        assert np.max(abs(tab[:,10:12]))<1e-8
        for i,n,c,h,dp,dm,avg,energy,peak,dr,da,db,cost,field,tide,shift in tab:
            assert abs(dr*n**3-1)<1e-6
            assert abs(avg-c/math.sqrt(2*n))*n**3 < .6
            assert abs(energy-c*c*h/(2*n))*n**3 < 1
            assert abs(cost-h*c*c*D)<1e-12
            assert shift>0
            assert abs(tide-2*n*n*D)<1e-8
            assert abs(field/math.sqrt(n)-c*math.sqrt(8*S)*math.log(1/RHO))<1e-12
    for a1,b1 in [(a,b),(b,z)]:
        diffs = np.max(abs(a1-b1),axis=0)
        # Sampled maxima have lower accuracy than integrals.
        print(dict(zip(HEADER[6:12],map(float,diffs[6:12]))))
        assert max(diffs[6:8])<1e-8 and diffs[8]<.01
    print('Symbolic identities, 66 cell integrations and data export passed.')


if __name__ == '__main__':
    identities()
    grids()
