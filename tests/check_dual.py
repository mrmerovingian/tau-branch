"""Independent checks for the two light directions, Eqs. (4), (6), (13), (26)."""
import sys
from pathlib import Path
import numpy as np
import sympy as sp
import mpmath as mp

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'analysis'))
from dual import regular,profile,CASES


def algebra():
    A,B,r,om,F,G,L,J,h,k = sp.symbols("A B r om F G L J h k", positive=True)
    # Differentiate m along the initial data and insert the two constraints.
    dr = (L*A+J*B)/2
    dA = h*L*A+J*(om**2-A*B)/(2*r)-F**2/(r*L)
    dB = -k*J*B+L*(om**2-A*B)/(2*r)-G**2/(r*J)
    dsigma = (h*L-k*J)/2
    dm2 = dr*(1-A*B/om**2)-r*(B*dA+A*dB-2*dsigma*A*B)/om**2
    assert sp.factor(dm2-(B*F**2/L+A*G**2/J)/om**2)==0
    u,v,R,w,z=sp.symbols('u v R w z',positive=True)
    S=u**2+v**2
    Q=u-v-2*R*w
    dh=lambda t: t.diff(R)+t.diff(u)*v/(2*R)-t.diff(v)*(w+v/(2*R))+t.diff(w)*(-2*w/R-z)
    assert sp.factor(dh(S)-v*Q/R)==0
    assert sp.factor(dh(Q)-(3*w+v/R+2*R*z))==0
    assert sp.factor(dh(dh(S**2))-2/R*(v**2*Q**2/R-S*(w+3*v/(2*R))*Q+S*v*dh(Q)))==0


def direct(z,h,t):
    with mp.workdps(38):
        z,h,t=map(mp.mpf,(z,h,t))
        K=lambda s: 2*mp.ellipk(-z*s/(t*(t+z+s)))/mp.pi
        return float(mp.quad(lambda s: K(s)/mp.sqrt(t+z+s),[0,h])/(2*mp.sqrt(t+z+h)))


def impulse(z,h,t,n):
    x=y=0.
    # At s=z-x, v=h-y the rectangle propagates to increasing s,v.
    # Trapezoid integration of the two coupled first-order equations (6).
    ds,dv=(z-x)/n,(h-y)/n
    a=np.arange(n+1)
    R=t+z+h-a[:,None]*ds-a[None,:]*dv
    k=.5/R
    P=np.zeros_like(k)
    W=np.zeros_like(k)
    # P input has no regular P on the edge h. W is generated there at x=z.
    W[0,:]=k[0,:]
    for m in range(1,2*n+1):
        i=np.arange(max(0,m-n),min(m,n)+1)
        j=m-i
        c=np.where(j>0,.5*dv,0.)
        d=np.where(i>0,.5*ds,0.)
        v=np.maximum(j-1,0)
        s=np.maximum(i-1,0)
        p=P[i,v]+c*k[i,v]*W[i,v]
        w=W[s,j]+d*k[s,j]*P[s,j]
        den=1-c*d*k[i,j]**2
        P[i,j]=(p+c*k[i,j]*w)/den
        W[i,j]=(w+d*k[i,j]*p)/den
    assert min(P.min(),W.min())>=0
    def integral(f,step):
        return step*(f.sum()-.5*(f[0]+f[-1]))
    # U_P vanishes on y=h; on x=z it equals 1/r-1/r_i.
    path1 = integral(W[-1,:]/np.sqrt(R[-1,:]),dv)
    path2 = 1/np.sqrt(R[0,-1])-1/np.sqrt(R[0,0])+integral(P[:,-1]/np.sqrt(R[:,-1]),ds)
    exact = direct(z,h,t)
    return max(abs(np.sqrt(t)*v-exact) for v in (path1,path2))


def test():
    algebra()
    for args in ((.75,.75,.25),(1.7,.45,.25),(.35,.28,.09)):
        for z,h,t in (args,(args[1],args[0],args[2])):
            p,w = regular(z,h,t,64)
            assert max(abs(p-direct(z,h,t)),abs(w-direct(h,z,t)))<2.e-14
            errors = np.array([impulse(z,h,t,n) for n in (64,128,256,512)])
            print('P impulse',z,h,t,errors)
            assert min(errors[:-1]/errors[1:])>3.94 and errors[-1]<1.e-4
    for i,case in enumerate(CASES):
        row,points=profile(*case)
        testrow,other=profile(*case,144,96)
        diff = np.max(np.abs(np.array(other)-np.array(points)))
        print('M, rho, C, max CDF difference',row['M'],row['rho'],row['trial'],diff)
        assert abs(row['incoming']-testrow['incoming'])<1.e-9
        assert 0<=row['incoming']<=1
        assert abs(row['trial']-testrow['trial'])<1.e-9 and diff<1.e-9
        assert abs(row['left']+row['middle']+row['right']-1)<1.e-11
        assert np.min(np.diff(np.array(points),axis=0))>-1.e-12
        if i==0:
            assert 4.25605<row['trial']<4.25607
            assert .596160<row['current']<.596254 and .798080<row['incoming']<.798127
            assert .183664<row['atom1']<.183698
    print('Selected identities and quadrature checks passed.')


if __name__=='__main__':
    test()
