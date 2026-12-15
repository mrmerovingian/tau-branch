"""Analytic and numerical checks of the radar strip. Run from the project root."""
from pathlib import Path
import json
import sys
import numpy as np
import sympy as s

if not __debug__:
    raise RuntimeError("Use normal Python, without -O")
ROOT=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(ROOT/'analysis'),str(ROOT/'tests')]
import radar
from check_interior_bound import I


def symbolic():
    # Differentiate the null constraint along the opposite characteristic.
    r,u,v,a,b,c,p,z,l,q,e=s.symbols('r ru rv sigma_u ruu phiu phi_v Z Lambda Q2 exp2sigma')
    F=l*r*r+q/r**2-1
    mixed=-u*v/r+e*F/(4*r)
    smixed=u*v/r**2+e*(1-2*q/r**2)/(4*r**2)-c*p/2
    pmixed=-(u*p+v*c)/r
    ruuv=sum(s.diff(mixed,x)*dx for x,dx in ((r,u),(u,b),(v,mixed),(e,2*a*e)))
    C=b-2*a*u+r*c*c/2
    assert s.simplify(v*C+r*(ruuv-2*smixed*u-2*a*mixed+v*c*c/2+r*c*pmixed))==0
    # Differentiation of A in the observer frame, allowing transverse derivatives.
    j,y,P,Z=s.symbols('j y P Z')
    K=(1+j*j-y*y)/r**2
    jp=r*((K-l-q/r**4)/2+(P*P+Z*Z)/4)
    yp=-r*P*Z/2
    Dy=-(j*j-y*y)+2*r*(j*jp-y*yp)/j+F
    assert s.simplify(Dy-r*r*((P*P+Z*Z)/2+y*P*Z/j))==0
    # Closed Friedmann branch. Verify the constraint and acceleration equation.
    g=(l*r*r-2)**2*(l*r*r+1)/(3*(l*r*r)**2)
    kinetic=8/(l*l*r**6)
    assert s.simplify(g+1-r*r*(l+kinetic/2)/3)==0
    assert s.simplify(s.diff(g,r)/(2*r)-(l-kinetic)/3)==0
    # Double root
    d=r-1
    assert s.factor(F.subs({l:s.Rational(1,2),q:s.Rational(1,2)})-d*d*(r+1)**2/(2*r*r))==0
    # C(infty) = sqrt(2)*log((3+sqrt(5))/4), via rational enclosures.
    value=I(2).sqrt()*((3+I(5).sqrt())/4).log()
    value.inside('0.3808144352786536','0.3808144352786537')
    print('Einstein constraints, FLRW, double root and coefficient verified')


def numeric():
    a=np.loadtxt(ROOT/'data/radar-axis.csv',delimiter=',',skiprows=1)
    m=np.loadtxt(ROOT/'data/radar-strip.csv',delimiter=',',skiprows=1)
    payload=(ROOT/'assets/radar-data.js').read_text()
    js=json.loads(payload.split('=',1)[1].strip().removesuffix(';'))
    assert a.shape==(18,9) and m.shape==(432,9) and np.isfinite(m).all()
    assert np.min(m[:,4:6])>0
    for c in (0,1):
        case=a[a[:,0]==c]
        assert np.array_equal(case[:,1],radar.SCALES)
        strips=m[m[:,0]==c]
        coarse=strips[strips[:,2]==32]
        fine=strips[strips[:,2]==64]
        assert len(fine)==len(coarse)==9*(13-2*c)
        other=[]
        error=0
        for row,line in zip(case,js[c],strict=True):
            param=row[1]
            model=radar.Profile(c,param)
            assert model.width==row[2]==line['L'] and line['a']==param
            assert np.allclose(line['stats'],row[3:],rtol=1e-13,atol=1e-13)
            selected=fine[fine[:,1]==param]
            for n in (32,64):
                original=strips[(strips[:,1]==param)&(strips[:,2]==n),3:]
                assert np.allclose(original,radar.side(model,n),rtol=1e-11,atol=1e-14)
            assert np.allclose(row[3:],model.quadrature(48),rtol=1e-11,atol=1e-14)
            assert np.allclose(line['edges'], selected[:,3:6],rtol=1e-13,atol=1e-13)
            assert np.allclose(line['profile'], model.sample(),rtol=1e-10,atol=1e-10)
            assert np.isclose(model.axis(model.r0)[0],1e-4 if c else 25/24,rtol=0,atol=1e-14)
            # The sampled peak is not an integral.
            refined=model.quadrature(96)
            error=max(error,np.max(abs(refined[:5]/row[3:8]-1)))
            other.extend(radar.side(model,128))
        other=np.array(other)
        e1=np.max(abs(coarse[:,5]-fine[:,5]))
        e2=np.max(abs(fine[:,5]-other[:,2]))
        assert error<2e-12 and np.min(other[:,1])>0 and e2<2e-8
        assert 3.7<e1/e2<4.3
        assert np.max(fine[:,6])<1.3e-9
        assert np.max(other[:,3])<3.3e-10
        assert np.all(np.diff(case[:,4])>0)
        if not c:
            assert abs(case[-1,5]/radar.TARGET-1)<8e-4
            assert np.all(np.diff(case[:,5])>0)
        else:
            assert np.all(case[:,2]==1/32)
            assert abs(case[-1,4]-case[-2,4]-2*np.log(2))<.004
        print('case',c,'integral rel.',error,'edge errors',e1,e2,
              'min margins (64,128)',min(fine[:,4]),min(other[:,1]))


if __name__=='__main__':
    symbolic()
    numeric()
