"""Two frame reconstructions, bounds on F and analytic margins for the late gradient."""
import csv
from fractions import Fraction as F
from math import cos, exp, isclose, sin, sqrt
from pathlib import Path
import sys

from check_focusing import arm, cot_interval
from check_parent_bounds import sin as sin_bounds


ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'analysis'))
import einstein_frame


def bounds():
    """All inequalities here use fractions and outward enclosures of the FLRW data."""
    data = arm(True) | arm(False)
    h = F(1,512)
    lo,hi = F('1.18')-h,F('1.18')
    r,R,u,U,*_ = data[-200]
    # H=-u, H_i/r_i<0. Affine normalization k^eta=r².
    rad0 = sin_bounds(lo)[0]/R
    rad1 = sin_bounds(hi)[1]/r
    assert F('1.030') < rad0 <= rad1 < F('1.033')
    assert 2*r*(u+r*cot_interval(hi)[0]) > 1
    slope = u*sin_bounds(lo)[0]+r*sin_bounds(lo)[0]*cot_interval(hi)[0]
    assert slope > F('.52')
    r,R,u,U,p,P,*_ = data[-60]
    threshold = 2*r*(u+r*(p+cot_interval(hi-F('.14'))[0]))
    assert threshold > F('3.40')
    r,R,*_ = data[230]
    assert sin_bounds(hi-F('.43'))[1]/r < F('.701')
    assert (rad0/F('.701'))**2 > F('2.15')
    # The conserved H²+r²−r⁶/300 gives H_inf. On [.60,T), H is increasing.
    r,R,u,U,*_ = data[600]
    assert F('1.014')**2 < u*u+r*r-R**6/300
    assert U*U+R*R-r**6/300 < F('1.015')**2
    assert F('.773') < F('.60')+r/F('1.015')
    assert F('.60')+R/u < F('.778')
    xd,XD = lo-F('.20')-F('.778')+h, hi-F('.20')-F('.773')+h
    Rd = sin_bounds(xd)[0]/(F('1.015')*h)
    optical = cot_interval(XD)[0]-cot_interval(lo)[1]
    cap = (rad1/(Rd*(1+rad0*slope*optical)))**2
    assert Rd>100 and optical>F('4.28') and cap<F('1.e-5')
    assert (F('1.08')/100)**2 < F('.000117')
    print('F cap',float(cap),'at readout, threshold at −.06',float(threshold))


def memory():
    """Positive Volterra source and a strict derivative of the late response."""
    h,L = F(1,512),F('.999')
    # s0=1/8, x in [−1/8,−1/16]. For all nested vertices the latest
    # lower edge of z is 1/8+2s0. Even z=5/8 is below the upper edge.
    s0=F(1,8)
    assert F(1,8)+2*s0 < F(1,2)
    assert 2*F(21,16)-2*s0 > F(5,8)
    fmin=F('.28')*(F(3,4)-F(5,8))
    direct = F(1,4)*F(1,16)*F(1,8)*fmin/F(22,16)**2
    value = F(2,3)*L*s0*h*h*direct/(4*F('.27'))
    assert value > F('1.06e-11')
    # G kernel. The first iterate on [9z/16,11z/16] has a definite slope.
    assert 2*F(11,16) <= 2*F(5,4)-1-s0
    assert F(11,16) < F(14,16)
    gain = L**2*(F(16,9)-F(16,11))
    kernel_lo = F(2,3)*L*s0*gain
    # exp(z)<1/(1-z) for z in (0,1)
    kernel_hi = F(23,16)/(1-2*h*F(23,16))
    assert kernel_lo > F('.0268') and kernel_hi < F('1.45')
    logarithmic = kernel_lo/kernel_hi-h/F('.12')
    assert logarithmic>F('.002')
    assert value*logarithmic/h > F('1.e-11')
    assert sin_bounds(F('.126')-2*h)[0] > F('.12')
    print('D_sig and d_xi D_sig exceed',float(value),float(value*logarithmic/h))


def tables():
    def rows(filename):
        with (ROOT/'data'/filename).open() as stream:
            return [dict((k,float(v)) for k,v in row.items()) for row in csv.DictReader(stream)]
    data = rows('einstein-frame.csv')
    geo = rows('affine-focusing.csv')
    fine = einstein_frame.solve(128000)
    assert len(data)==len(fine)==len(geo)==974
    start = data[0]
    ti,ri,Hi = (start[k] for k in ('eta','r','H'))
    T = data[-1]['eta']+1/512
    k,kap = Hi/ri,ri/(T-ti)
    for a,original,high in zip(data,geo,fine):
        for col in ('eta','xi','r','H','R','minus','lambda'):
            assert a[col]==original[col]
        for key,v in zip(einstein_frame.HEADER,high):
            assert isclose(a[key],v,rel_tol=2.e-8,abs_tol=2.e-8), (key,a[key],v)
        t,r,H,x = (a[key] for key in ('eta','r','H','xi'))
        optical = sin(t-ti)/(sin(x)*sin(start['xi']))
        assert abs(a['s']-optical)<1.e-11
        assert abs(a['threshold']+2*a['minus']/a['R'])<1.e-11
        tangent = 1/start['R']-start['minus']*optical
        assert abs(1/(sqrt(a['cap'])*a['R'])-tangent)<1.e-11
        assert a['F_zero']<=a['cap']+1.e-11
        for mode in ('zero','regular'):
            f,z=a['F_'+mode],a['Z_'+mode]
            assert f>0
            af=sqrt(f)/r
            if mode=='zero':
                assert abs(af-exp(k*(t-ti))/ri)<1.e-11
                hf=k/af
                dh=-hf**2
                pi=sqrt(2*(1+k*k))/af
                potential=pi**2
            else:
                assert abs(1/af-kap*(T-t))<1.e-11
                hf=kap
                dh=0
                pi=sqrt(2)/af
                potential=3*kap**2+pi**2
            # Both Einstein equations and the canonical normalization.
            assert abs(3*(hf**2+af**-2)-pi*pi/2-potential)<1.e-11
            assert abs(dh-af**-2+pi*pi/2)<1.e-11
            assert abs(z*(pi*af)**2/f+6*(hf*af-H/r)**2-(pi*af)**2)<1.e-7
    assert data[-1]['cap'] < 1.e-5 and data[-1]['F_regular']>1
    print('Both exact histories and the optical bound verified at',len(data),'samples')


if __name__ == '__main__':
    bounds()
    memory()
    tables()
