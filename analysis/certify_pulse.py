"""Rational upper bounds on the full slab, independent of its numerical mesh."""
from fractions import Fraction as Q
from transit import save


def causal():
    from certify_branch import quadrature,f
    lam=Q('.05317')
    # x0(t) via cosh(3 sqrt(lam) t). After term 12 the successive
    # ratios are <1/2, so one extra copy of term 12 bounds the tail.
    for t,lo,hi in [('1.03','1.79','1.80'),('3.74','4.69','4.70'),('3.81','4.77','4.78')]:
        y=9*lam*Q(t)**2
        term=Q(1)
        total=Q(0)
        for i in range(1,13):
            term*=y/(2*i*(2*i-1))
            total+=term
        c=(Q('1.8078')+2*lam)/(2*lam)
        assert y<8 and Q(lo)**3<1+c*total<1+c*(total+term)<Q(hi)**3
    assert Q('1.80')**3*Q('1.01')<Q('1.81')**3
    assert Q('4.78')**3*Q('1.01')<Q('4.80')**3
    assert Q('4.69')**3*Q('.99')>Q('4.65')**3
    # Signs exhaust positive roots by Descartes.
    for r,sign in [('1.81',1),('1.94',-1),('2.07',1),('2.3',-1)]:
        for mass in (Q(0),Q('1e-12')):
            assert (f(Q(r))-2*mass/Q(r))*sign>0
    eta=lambda a:quadrature(Q(a) if a else None)
    assert eta('1.79')[0]>Q('.8')
    assert eta('4.69')[0]>Q('1.71')
    assert eta('4.78')[1]<Q('1.74')
    assert eta(None)[1]<Q('2.612')
    gap=Q('.99')*Q('.964')
    assert Q('2.612')-gap<Q('1.71')<Q('1.74')<Q('.80')+gap


def certify(closed=False):
    h=Q('2e-5') if closed else Q(0)
    # Bootstrap bounds in notes/pulse.md. The first ray and boundary b
    # are enclosed separately in station.py. All 'd' variables are absolute.
    a=Q('.019')
    M=Q('1e-12')
    w=Q('.84')
    low=Q('.99')
    high=Q('2.09')
    zone=Q('1.02')
    speed=Q('1.2')
    dt=Q('.0024')
    # exp(+/- .08) bounded by 1/(1-.08) and 1-.08.
    assert Q('1.99')/Q('2.073')*Q('.92')>w
    assert Q('2.01')/Q('2.069')*Q('2.073')/Q('.92')<Q('2.4')
    assert dt*speed<Q('.01')
    assert Q('.99')*12>11 and Q('.99')*7>6
    # g=H'(y) alpha, |alpha'|=|beta_i|alpha, H'' <= 6.
    g=Q(375)
    dg=speed*g+6*200**2*zone
    dgamma=M/(w*a*low)
    dj_over_a=M/(w*low*a**3)*(Q('.046')*g*zone+speed+high*Q('2.2')/low)
    e=2*dgamma/a**2
    de=2*e+2*dj_over_a+2*h*dgamma/Q('.999')
    cfac=2*M*zone**4/(3*w)
    dc=cfac*g/a**2
    # |4Lb/r-6/a+Z| < 6/a throughout the absorption band.
    assert Q('.99')*(1-Q('.046')*speed)/zone>Q('.89')
    assert zone*(1+Q('.046')*speed)/low<Q('1.1')
    ag=cfac*(dg/a+6*g/a**2)
    dk=dc/low**3+2*Q('2.2')*M/(w*a**3)
    assert dgamma<Q('1e-8') and dc<Q('1e-6') and dk<Q('2e-6')
    assert ag<Q('3e-5') and de<Q('1.1e-5')
    # Compare at the SAME dust time, not the same null parameter.
    c=Q('1.862')
    k=Q('1.81')
    lam=Q('.05317')
    # P=U/a. Sup |delta A| <= dt sup |delta P|.
    fp=lam+k/low**3+10*c/low**6
    force=dk/(2*low**2)+2*dc/low**5
    impulse=M/(w*a**2*low)
    assert dt**2*fp<1
    dp=(dt*force+impulse)/(1-dt**2*fp)
    da=dt*dp
    # Z=L_t, Z_t=L(2lam+K/(2A^3)-8C/A^6)-ZP/A+J/r+3(aG+6C)/(2Gamma A^5).
    inv=Q('1.00002') if closed else Q('1.000001')
    dlcoef=2*lam+k/(2*low**3)+8*c/low**6
    dzcoef=speed/low
    dacoef=high*(3*k/(2*low**4)+48*c/low**7)+speed**2/low**2+45*c*inv/low**6
    fixed=(dacoef*da+h*inv*da/low**2+high*(dk/(2*low**3)+8*dc/low**6)+dzcoef*dp+
           dj_over_a/low+3*inv*(ag+6*dc+6*c*dgamma*inv)/(2*low**5))
    assert dt*(dzcoef+dt*dlcoef)<1
    dz=dt*fixed/(1-dt*(dzcoef+dt*dlcoef))
    dl=dt*dz
    assert max(dp,dz)+dt*4<Q('.08')
    # a-derivatives at constant t on the last ray, cf. beam-future.md.
    b=high*dgamma+dl+da
    z=speed*dgamma+dz+dp
    dx=3*high**2*da
    dv=3*high**2*dp+6*high*speed*da
    X=3*high**2*b
    Xdot=6*high*speed*b+3*high**2*z
    DK=(speed**2+h+e+3*lam*high**2+3*c/low**4)*b+high*(2*speed*z+de)+ag/low**3
    assert max(dx,dv,X,Xdot,dk,DK,e,de,dgamma)<Q('.0001')
    # A receiver on [.034,.036] is between the opacity bands.
    assert Q('2.01')/Q('2.069')*Q('1.01')/Q('.92')<Q('1.09')
    deficit=M/(Q('1.09')*Q('.036')*zone)
    curvature=deficit*Q('1.999')/(Q('.036')*Q('4.8'))**2
    ceiling=2*M/(w*Q('.034')*low*(Q('.034')*Q('4.65'))**2)
    assert curvature>Q('1.67e-9') and ceiling<Q('2.83e-9')
    assert Q('1.67')*Q('.8')-Q('.35')>Q('.95')>Q('2.83')*Q('.2')+Q('.35')
    if closed:
        assert e<Q('4e-7') and de<Q('1e-5') and DK<Q('4e-5')
        assert X<Q('3e-6') and Xdot<Q('3e-6')
        assert dx+Q('.00037')<Q('.001') and dv+Q('.000526')<Q('.001')
        assert dj_over_a<h and 2*speed*(dz+inv*dp)/low**2<h/high**2
    # Surface, just inside the sphere. b>=1.99 and Z < -.91.
    ratio=Q('.99')*Q('1.99')/Q('1.01')+Q('.91')
    assert ratio>Q('2.85')
    if not closed:assert 2*(1+Q('.0091')/(3*Q('.9909')))<2*Q('.999')*ratio
    return dict(gamma=dgamma,J_over_a=dj_over_a,curvature_parameter=e,
                D_curvature_parameter=de,delta_C=dc,aG=ag,delta_K=dk,delta_P=dp,
                delta_A=da,delta_Z=dz,delta_L=dl,delta_x=dx,delta_xdot=dv,
                Dx=X,Dxdot=Xdot,DK=DK,deficit_lower=deficit,curvature_lower=curvature,curvature_upper=ceiling)


def outward(x,lower):
    n=10**18
    raw=(x*n)//1 if lower else -((-x*n)//1)
    return str(raw//n)+'.'+str(raw%n).zfill(18)


if __name__=='__main__':
    causal()
    tab=[]
    for key,value in certify().items():
        lower=key.endswith('_lower')
        tab.append(dict(quantity=key,side='lower' if lower else 'upper',bound=outward(value,lower)))
        print(key,tab[-1]['bound'])
    save('pulse-bounds.csv',tab)
