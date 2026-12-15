"""Algebraic identities and independent quadrature. No network or file writes."""
from pathlib import Path
from math import log, sqrt
import json
import numpy as np
import sympy as s
import mpmath as mp


root=Path(__file__).resolve().parents[1]
r,j,H,P,L,h,q,t=s.symbols('r j H P lambda h Q t',real=True)
F=L*r**2-1
dj=(j*j-F)/(2*r)+r*P**2/4
dP=(2*j/r-H)*P
dH=L+2*j*H/r-H**2
def deriv(a):
    return sum(s.diff(a,y)*dy for y,dy in ((r,-j),(j,dj),(P,dP),(H,dH)))

def zero(a):
    assert s.cancel(a)==0,a

C=2*r*j*H-j*j+F+r*r*P*P/2
H0=s.solve(C,H)[0]
zero(deriv(C).subs(H,H0))
zero((deriv(r*P/(2*j))*2*j/(r*P)*r/j).subs(H,H0)-F/j**2)
zero(dj*r/j**2-s.Rational(1,2)-(r*P/(2*j))**2+F/(2*j*j))
zero((P**2-L-2*dj/r).subs(P,2*h*j/r)-((2*h*h-1)*j*j-1)/r**2)
zero(deriv(H)+H**2-L-2*j*H/r)
f=(F+q**2/r**2)/(1+q*q)
zero(r*s.diff(f,r)/2-f-(1-2*q*q/r**2)/(1+q*q))
zero(deriv((1/j**2+1)/(r*P/(2*j))-2*(r*P/(2*j))).subs(H,H0).subs(L,0))
W=s.Function('W')(r)
# Check both constraints using the induced 3-metric in areal coordinates.
theta=s.symbols('theta')
xyz=[r,theta,s.symbols('psi')]
g=s.diag(1/W,r*r,r*r*s.sin(theta)**2)
Gamma=[[[s.simplify((s.diff(g[i,k],xyz[l])+s.diff(g[i,l],xyz[k])-s.diff(g[k,l],xyz[i]))/(2*g[i,i])) for l in range(3)] for k in range(3)] for i in range(3)]
ric=sum(sum(s.diff(Gamma[k][i][i],xyz[k])-s.diff(Gamma[k][i][k],xyz[i])+
            sum(Gamma[k][i][i]*Gamma[m][k][m]-Gamma[k][i][m]*Gamma[m][i][k] for m in range(3))
            for k in range(3))/g[i,i] for i in range(3))
zero(s.trigsimp(ric)/2-(1-W-r*s.diff(W,r))/r**2)
v=s.Function('v')(r)
def momentum(A,B):
    return s.sqrt(W)*(-2*s.diff(B,r)+sum(Gamma[k][k][0]*(A-B) for k in [1,2]))
zero(momentum(-s.diff(v,r),-v/r))
zero(momentum(H,0)-2*H*s.sqrt(W)/r)
print('PASS symbolic equations, first integral and spherical constraints')

def data(name):
    return np.loadtxt(root/'data'/('origin-'+name+'.csv'),delimiter=',',skiprows=1)
a=data('collapse').reshape(2,7,3,3,15)
b=data('rays').reshape(8,3,3,6)
assert np.isfinite(a).all() and np.isfinite(b).all()
assert np.all(a[:,:,2,:,14]<1e-9)
assert np.all(a[:,:,:,:,11]>1) and np.all(a[:,:,:,:,12:14]*[-1,1]>0)
assert np.all(a[:,:,:,:,11]**2*a[:,:,:,:,0]<1)
diff=abs(a[:,:,2]-a[:,:,1])/(1+abs(a[:,:,2]))
assert diff[...,4:10].max()<2e-11 and diff[...,11:14].max()<2e-9
assert np.all(np.diff(a[:,:,2,:,9],axis=1)>0)
assert abs(a[:,-1,2,:,9]-a[:,-1,2,:,10]).max()<.00025
# Lambda=0 gives a first integral. Use it to integrate X and the field
# without evolving a differential equation and compare to the RK trajectory.
x,wt=np.polynomial.legendre.leggauss(48)
errors=[]
for row in a[0,:,2].reshape(-1,15):
    lam,rho,n,N,u,h0,length,T,logB,ratio,limit,R,Hstar,dt,res=row
    knots=np.unique(np.minimum([0.,1.,3.,7.,14.,28.,45.,u],u))
    widths=np.diff(knots)[:,None]/2
    y=knots[:-1,None]+(1+x)*widths
    z=n-1/n
    inv=np.exp(-2*y)
    hh=(z+np.sqrt(z*z+2*(1+inv)))/2
    dX=widths*wt/(.5+hh**2+.5*inv)
    errors.append(max(abs(dX.sum()+log(rho)),abs((2*hh*dX).sum()/length-1)))
    # Exact backward solution for lambda=0: arj=1-integral a dt_minus.
    # U_* = (n^2-1)/(a_* R^2), a_* = sqrt(2)*n/R.
    assert abs(-Hstar*R*sqrt(2)*n/(n*n-1)-1)<1e-9
assert max(errors)<5e-11
# Independent exact Just solution, Li (7.3). Solve for the two times
# in logarithmic variables so even y1~exp(-90000) is representable.
def just(n,rho):
    with mp.workdps(65):
        a=mp.mpf(n)-1/mp.mpf(n)
        eps=(1-a/mp.sqrt(a*a+2))/2
        y0=2*eps**2/(1+2*eps+mp.sqrt(1+4*eps-4*eps**2))
        hcoef=mp.sqrt(eps*(1-eps)/2)
        logy=mp.log(y0)+mp.log(rho)/eps
        for _ in range(8):
            logy=mp.log(y0)+(mp.log(rho)-(1-eps)*(mp.log1p(-mp.exp(logy))-mp.log1p(-y0)))/eps
        y=mp.exp(logy)
        assert abs(hcoef/(eps-y0)-n)<mp.mpf('1e-50')
        assert abs((eps-y0)/mp.sqrt(y0*(1-y0))-1)<mp.mpf('1e-50')
        logj=mp.log(eps-y)-(logy+mp.log1p(-y))/2
        field=2*hcoef*(mp.log1p(-y)-logy-mp.log1p(-y0)+mp.log(y0))
        R=mp.exp((1-eps)*(mp.log1p(-eps)-mp.log1p(-y0))+eps*mp.log(eps/y0))
        logB=mp.log((1-2*eps)*(eps-y)/(rho*rho*y*(1-y)))
        return np.array([logj,hcoef/(eps-y),field,logB,R],float)
exact=[]
for row in a[0,:,2].reshape(-1,15):
    ref=just(int(row[2]),float(row[1]))
    measured=row[[4,5,6,8,11]]
    exact.append(np.max(abs(measured-ref)/(1+abs(ref))))
print("Largest scaled discrepancy with the Just solution",max(exact))
assert max(exact)<1e-12
assert b[:,:,:,3].min()>.8 and b[:,2,:,5].max()<4e-7
assert abs(b[:,2,:,3]-b[:,1,:,3]).max()<3e-5
assert np.all(np.diff(abs(b[:,2,:,3]-b[:,2,:,4]),axis=0)<0)
for k,z,N,num,ref,err in b.reshape(-1,6):
    assert abs(ref-(2*z*z-sqrt(z**4+.1)))<1e-14
js=(root/'assets/origin-data.js').read_text().split('=',1)[1].rstrip(';\n')
payload=json.loads(js)
np.testing.assert_array_equal(payload['series'],a[:,:,2].reshape(-1,15))
np.testing.assert_array_equal(payload['rays'],b[:,2].reshape(-1,6))
print('PASS 126 homogeneous runs, 72 null triangles, 21 independent integrals, CSV and HTML data')
print('Largest independent quadrature discrepancy',max(errors))
