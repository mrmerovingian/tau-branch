"""Exact inequalities for a pressure law with a regular bounce and DEC."""
from fractions import Fraction as R
from math import factorial
from certify_branch import sqrt_lo,sqrt_hi
from transit import save

h=R('.8')
charge=R('.9999')
S=R('1.02')
d2=1-h*charge
Kout=2-4*charge/(3*S)
lam=charge/(3*S**4)
M=R('1e-16')


def cos_bound(t):
    # Alternating bounds; argument sqrt(h) t <= 1.2.
    t=R(t)
    assert h*t*t<2
    z=-h*t*t
    series=sum(z**i/factorial(2*i) for i in range(13))
    return series+z**13/factorial(26),series


def causal():
    def A(t,lo):
        c0,c1=cos_bound(t)
        return (1-(sqrt_hi(d2)*c1 if lo else sqrt_lo(d2)*c0))/h
    assert cos_bound('1.237')[0]>sqrt_hi(1-h)>sqrt_lo(1-h)>cos_bound('1.238')[1]
    for r,x,y in [('1.015','1.271','1.272'),('1.02','1.282','1.283'),('.99','1.215','1.216')]:
        assert A(x,False)<R(r)<A(y,True)
    assert A('0',True)>R('.6908') and A('.082',False)<R('.70')
    # (arcsin(sqrt(h)*a))/sqrt(h) <= a/sqrt(1-ha²)
    assert R('1.272')-R('1.237')+R('.046')/sqrt_lo(1-h*R('.046')**2)<R('.082')
    assert A('1.20',False)*R('1.001')<R('.99')
    assert R('1.001')*A('1.20',False)<R('.989')
    assert (1-R('.989'))**2-R('.0001')-2*M>0
    # Tail with y=S/A. The only interior critical point of f is a minimum.
    f=lambda y:lam*S*S+Kout/S*y**3-h*y*y
    crit=2*h*S/(3*Kout)
    assert 0<crit<1
    n=2048
    lo=hi=0
    for i in range(n):
        l=R(i,n);r=R(i+1,n)
        bottom=min(f(l),f(r),f(crit) if l<=crit<=r else f(l))
        top=max(f(l),f(r))
        lo+=int(sqrt_lo(1/top)*10**12)
        hi+=int(sqrt_hi(1/bottom)*10**12)
    eta_lo=R('1.282')+R(lo,n*10**12)
    eta_hi=R('1.283')+R(hi,n*10**12)
    width=R('.995')*(R('1.237')-R('.036')/sqrt_lo(1-h*R('.036')**2))
    assert eta_hi<R('3.46')
    assert eta_hi-width<R('2.31')<R('2.35')<R('1.20')+width
    return dict(eta_final_lower=eta_lo,eta_final_upper=eta_hi,
                light_distance_lower=width,latest_start_upper=eta_hi-width,earliest_end_lower=R('1.20')+width)


def slab():
    # Box until first exit. A,L are compared with A_i and L_i. P,Z with
    # initial velocities. d is loss of Gamma. J and G are a-derivatives on v.
    a=R('.019');lo=R('.68');hi=R('1.02')
    time=R('.001');w=R('.55');speed=R('.50');z=R('1.1')
    gam=R('.447');inv=1/gam
    assert gam**2<1-h-R('1e-8')
    assert R('.89')*R('.69')/R('1.015')*R('.95')>w
    assert R('.90')/R('.95')<1
    assert R('.90')*R('.70')/R('1.015')/R('.95')<R('.66')
    assert (1+R('.0011')/lo)<R('1.002')
    assert R('1.015')/gam+R('.002')<R('2.28')
    # Different absorption bands require different derivative bounds.
    dg=M/(w*lo*a)
    dj_free=M/(w*lo*a**3)*(z+R('2.28')*R('1.5')/lo)
    dj=dj_free;dc=ag=0
    for left,length in [(R('.019'),R('.01')),(R('.039'),R('.005'))]:
        alpha=1/(length*R('.69'))
        g=R('1.875')*alpha
        ga=6*g+6*alpha**2*R('.71')
        dj=max(dj,M/(w*lo*left**3)*(R('.046')*g*R('.71')+z+R('.71')*R('1.5')/lo))
        coeff=2*M*R('.71')**2/w
        dc=max(dc,coeff*g/left**2)
        ag=max(ag,coeff*(ga/left+5*g/left**2))
    de=2*dg/a**2
    De=2*de+2*dj+2*h*dg*inv
    dk=3*M/(w*a**3)+dc/lo
    assert dg<R('1e-8') and dc<R('1e-8') and dk<R('1e-8')
    # P_t=-K/(2A²)+q/A³ - m' chi/(a²w²A)
    k=R('2.01');q=R('1.001')
    coef=k/lo**3+3*q/lo**4
    dp=(time*(dk/(2*lo**2)+dc/lo**3)+M/(w*a*a*lo))/(1-time*time*coef)
    da=time*dp
    # Z_t=L(K/(2A³)-2q/A⁴)-ZP/A+J/r+(aG+4q)/(2Gamma A³)
    L=R('2.28')
    dL=k/(2*lo**3)+2*q/lo**4
    dA=L*(3*k/(2*lo**4)+8*q/lo**5)+(speed*z+h*inv)/lo**2+6*q*inv/lo**4
    fixed=(dA*da+L*(dk/(2*lo**3)+2*dc/lo**4)+z*dp/lo+dj/lo+
           inv*(ag+4*dc+4*q*inv*dg)/(2*lo**3))
    dz=time*fixed/(1-time*(speed/lo+time*dL))
    dl=time*dz
    assert max(dp,dz)+time*6*inv<R('.05')
    b=hi*inv*dg+dl+da
    u=speed*inv*dg+dz+dp
    DK=(speed**2+h+de+q/lo**2)*b+hi*(2*speed*u+De)+ag/lo
    assert max(da,dp,b,u,dk,dc,ag,de,De,DK)<R('1e-8')
    # During the pulse: rho=(P²+e)/A²+2(PZ-J/a)/(LA).
    # Convert to 3(P²+e)/A² using Gamma L=A+B and J/a=-h/gamma+error.
    drho=2*((speed*u+dj+h*dg*inv**2+de)*inv/lo**2+
            (speed**2+h+de)*b*inv/lo**3)
    dpt=inv*(hi*ag+4*q*b)/(2*lo**5)
    assert drho+dpt<R("1e-6")
    assert (6*lo-4*q)/hi**4>drho+dpt+R('.05')
    # After the pulse beta=DA/A. This lower bound applies on both branches.
    eps=R('1e-8');beta=R('1e-6')
    for radius,K0,q0 in [(lo,R(2),charge),(S,Kout,0)]:
        assert radius*(3*(K0-eps)-eps)-4*(q0+eps)-eps-(4*(q0+eps)*beta+eps)/2>R('.07')
    # The measured loss of radial gradient; a between the two absorbers.
    low=M/(R('.66')*R('.036')*R('.71'))
    high=M/(w*R('.034')*lo)
    assert low>R('5.9e-15') and high<R('8e-15')
    assert R('5.9')*R('.8')-1>3>8*R('.2')+1
    return dict(delta_Gamma=dg,delta_J_over_a=dj,delta_q=dc,aG=ag,delta_e=de,De=De,
                delta_K=dk,delta_A=da,delta_P=dp,delta_Z=dz,delta_L=dl,DA=b,DP=u,DK=DK,
                rho_error=drho,pt_error=dpt,signal_lower=low,signal_upper=high)


def exact(q,lower):
    n=10**24
    v=(q*n)//1 if lower else -((-q*n)//1)
    return str(v//n)+'.'+str(v%n).zfill(24)


if __name__=='__main__':
    checks={**causal(),**slab()}
    rows=[dict(quantity=k,bound=exact(v,k.endswith('_lower'))) for k,v in checks.items()]
    save('dec-bounds.csv',rows)
    for row in rows:
        print(*row.values())
