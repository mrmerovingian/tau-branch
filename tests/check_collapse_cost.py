"""Local identities for the two asymptotically flat arguments and the homogeneous cone."""
import mpmath as mp
import sympy as s


def zero(expr):
    assert s.cancel(expr)==0,expr


# Null coordinate identities in the fixed mass estimate, z = -2 r r_u.
r,ru,rv,b,bu,P,Q=s.symbols('r r_u r_v Omega2 Omega2u Phi_u Phi_v')
z=-2*r*ru
ruu=bu*ru/b-r*P**2/2
ruv=-(ru*rv+b/4)/r
M=r/2+2*r*ru*rv/b
Mu=s.diff(M,r)*ru+s.diff(M,ru)*ruu+s.diff(M,rv)*ruv+s.diff(M,b)*bu
zero(Mu+r*r*rv*P**2/b)
zero(-2*(ru*rv+r*ruv)-b/2)
zero(z*2*rv/b-(r-2*M))
zero(ruu/ru-bu/b+r*P**2/(2*ru))
# d_z=(2/Omega^2)d_v
bv=s.symbols('Omega2v')
rvv=bv*rv/b-r*Q**2/2
zero(2/b*(2*rvv/b-2*rv*bv/b**2)+r*(2*Q/b)**2/2)

# Inclined initial surface and advanced chart.
R,L,a,G=s.symbols('R lambda a G',positive=True)
gamma2=R**2/(2*(1-L/R**2))
p=2*L/R**2-1
zero(gamma2*(1-p**2)-2*L)
zero(gamma2*(1-p)-R**2)
zero(gamma2*a**2/R**2-a**2/(2*(1-L/R**2)))
zero(gamma2*a**2-(R**2-L)*R**2*L*(a/(R**2-L))**2/2-R**2*a**2/2)

# Compatibility equation for C = Dm - r^2 (D phi)^2/(2b).
b,m,P,Q,T,B=s.symbols('b m phi_r Dphi Dm Db')
F=1-2*m/r
lam=b*F/2
Lr=b*m/r**2
mr=r*r*F*P**2/4
br=b*r*P**2/2
Qr=-(Q+lam*P)/r
DP=Qr-Lr*P
Dmr=sum(s.diff(mr,x)*dx for x,dx in ((m,T),(r,lam),(P,DP)))
Tr=Dmr+Lr*mr
C=T-r*r*Q**2/(2*b)
zero(br*C+b*sum(s.diff(C,x)*dx for x,dx in ((T,Tr),(r,1),(Q,Qr),(b,br))))
# Orthonormal frame and geodesic equation in the advanced gauge.
g=s.Matrix([[-2*b*L,b],[b,0]])
V=s.Matrix([[1,1],[L-b*G/2,L+b*G/2]])
for entry in V.T*g*V/(b*b*G)-s.diag(-1,1):
    zero(entry)
zero(-2*G*((B-b*G*br/2)/b-(B/b+Lr))-(2*Lr*G+br*G**2))
print('PASS double-null focusing, inclined constraints, radial compatibility and observer frame')

# Exact longitudinal half length in the Just family. Integrate in log y,
# removing the leading elementary term to avoid a long, flat integrand.
mp.mp.dps=50
for rho in (mp.mpf('.5'),mp.mpf('.8')):
    ratios=[]
    for n in [8,32,128,512,2048]:
        v=n-1/mp.mpf(n)
        alpha=(1-v/mp.sqrt(v*v+2))/2
        y0=2*alpha**2/(1+2*alpha+mp.sqrt(1+4*alpha-4*alpha**2))
        L0=1/((1-y0)**(1-alpha)*y0**alpha)
        logy=mp.log(y0)+mp.log(rho)/alpha
        for _ in range(5):
            logy=(mp.log(rho/L0)-(1-alpha)*mp.log1p(-mp.exp(logy)))/alpha
        hi=mp.log(alpha)
        base=(alpha**(2*alpha)-mp.exp(2*alpha*logy))/(2*alpha)
        corr=mp.quad(lambda t:mp.exp(2*alpha*t)*mp.expm1((1-2*alpha)*mp.log1p(-mp.exp(t))),
                     [max(logy,hi-125),hi])
        width=L0*(alpha/(1-alpha))**(.5-alpha)*(base+corr)
        ratios.append(float(width*mp.sqrt(2)/(n*(1-rho**2))))
    assert abs(ratios[-1]-1)<.00002
    print('Cone length / asymptotic, rho',float(rho),ratios)
