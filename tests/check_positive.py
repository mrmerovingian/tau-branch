"""Check the positive-curvature control, independent initial quadrature and future bounds."""
import csv
import sys
import math
from fractions import Fraction as Q
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'analysis'))
from positive import H
from pulse import launch,initial,future
from branch import K,LAM,C,potential
from autonomy import root,integral
from certify_pulse import certify


def proof():
    tab=certify(True)
    with (ROOT/'data/positive-bounds.csv').open() as f:
        for item in csv.DictReader(f):
            assert abs(float(tab[item['quantity']])-float(item['bound']))<1.1e-18
    # Estimates after the last ray in notes/positive-future.md.
    u=Q('0.000001')
    small=Q('0.0000204')
    assert Q('5.3')*1000*u+Q('3.3')*Q('4.5')*2*u+Q('10.2')*6*Q('1.15')*small<6800*u
    M=1320*u
    I=Q('3.3')*Q('4.5')*40*u+Q('10.2')*(6*Q('1.15')*10*u+Q('3.2')*small*M)
    assert Q('5.3')*3*u+I<M and Q('4.13')*3*u+Q('1.4')*I<1840*u
    assert (1-6800*u)*(1-450*u)**3>Q('.997')**3
    assert 1840*u/(3*(1-6800*u))<620*u and 2*M/(3*(1-6800*u))<890*u
    assert Q('4.998e-5')-Q('.0025')**2/(4*Q('2.991'))>Q('1.23e-5')*4*(1+450*u)
    assert Q('2.984')/(25*(1+450*u))>Q('.119')
    for R in [2.066,2.069,2.073,2.15446]:
        assert potential(R)-2e-12/R>.00017


def incoming():
    # Integrate the first integral in A instead of stepping the acceleration.
    r=root(lambda a:LAM*a**6+K*a**3-C-H*a**4,1,1.0001)
    assert 1<r**3<1.000011 and 3*H/r**2-3*(LAM+C/r**6)<-5.7
    # A=r+s² removes the endpoint singularity. Cancel A-r algebraically.
    def integrand(s):
        a=r+s*s
        geom=lambda n:sum(a**j*r**(n-1-j) for j in range(n))
        return 2*a/math.sqrt(LAM*geom(6)+K*geom(3)-H*geom(4))
    eta=(math.asin(math.sqrt(H))-math.asin(.05*math.sqrt(H)))/math.sqrt(H)
    return root(lambda a:integral(integrand,math.sqrt(a-r),256)-eta,2.069,2.073)


def check():
    proof()
    radius=incoming()
    with (ROOT/'data/positive.csv').open() as stream:
        table=[{k:float(v) for k,v in row.items()} for row in csv.DictReader(stream)]
    assert len(table)==12
    for (key,rows),out in zip(launch(True),table,strict=True):
        bit,n,mass,mix=key
        assert key==tuple(out[k] for k in ('bit','n','mass','noise'))
        assert abs(out['R_i']-radius)<1e-9 and out['R_end']>2.066
        assert abs(rows[-1]['K']-K-2*mass)<5e-14
        for row in rows:
            (e,de,dk,DK),(dx,dv,X,V)=initial(row)
            assert H-1e-17<=e<=2.04e-5 and abs(de)<1e-5
            assert abs(dk)<2e-6 and abs(DK)<4e-5
            assert max(abs(dx),abs(dv))<.001 and max(abs(X),abs(V))<3e-6
            assert row['rho']>0 and row['L']>.99
        for a in [.022,.035,.042,.25,1.]:
            row=min(rows,key=lambda p:abs(p['a']-a))
            for z in future(row,[t for t in (0,.05,1.,3.77,12.) if t>=row['t']],64):
                assert z['rho']>1.23e-5
                if a==.035 and z['t']==3.77:
                    assert abs(out['contrast']-(z['kappa_tan']-H/z['A']**2))<2e-18
        if mass==1e-12 and mix<=.2:
            assert (out['contrast']>1.3e-9 if bit==0 else out['contrast']<.6e-9)
        assert out['rho_surface_t0']>5.99e-5
    print('OK: first ray independent quadrature, 12 solutions, mass matching, sign, readout')


if __name__=='__main__':
    check()
