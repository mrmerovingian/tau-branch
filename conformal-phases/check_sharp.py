"""Symbolic comparisons and independent grid test of the paired impulse response."""
import math
import numpy as np
import sympy as sp


def algebra():
    a,x,b,u=sp.symbols('a x b u',real=True)
    potential=(sp.integrate(sp.exp(u-x),(u,a,x))+sp.integrate(sp.exp(x-u),(u,x,b))
               +sp.exp(a-x)+sp.exp(x-b))/2
    assert sp.simplify(potential-1)==0
    z,h,t=sp.symbols('z h t',positive=True)
    y=sp.Symbol('y', real=True)
    R=t+x+y
    X=(z-x)*(h-y)/((t+z+h)*R)
    assert sp.factor(X.diff(x)*X.diff(y)-X*(1+X)/R**2)==0
    assert sp.factor(X.diff(x,y)-(1+2*X)/R**2)==0
    G=sp.Function('G')(x,y)
    P,W=[-sp.sqrt(R)*(G/sp.sqrt(R)).diff(i) for i in (x,y)]
    subs={G.diff(x,y):-G/(4*R**2)}
    assert sp.simplify((P.diff(y)+W/(2*R)).subs(subs))==0
    assert sp.simplify((W.diff(x)+P/(2*R)).subs(subs))==0
    l,r,j=sp.symbols('l r j',positive=True)
    A=l+r
    B=A**2+2*j
    eta=-j/B
    assert sp.factor(1+2*eta-A**2/B)==0
    assert sp.factor((A*l+A*r)/B-2*eta-1)==0
    assert sp.simplify((A**2+2*j)**2/B-B)==0
    # Check the examples in the text with rational weights.
    assert (1-sp.Rational(1,4))*sp.Rational(4,9)==sp.Rational(1,3)
    assert (4-1)*sp.Rational(2,9)==sp.Rational(2,3)


def impulse(z,h,t,x,y,n):
    # At s=z-x, v=h-y the rectangle propagates to increasing s,v.
    # Trapezoid integration of the two coupled first-order equations (21).
    ds,dv=(z-x)/n,(h-y)/n
    a=np.arange(n+1)
    R=t+z+h-a[:,None]*ds-a[None,:]*dv
    k=.5/R
    P=np.zeros_like(k)
    W=np.zeros_like(k)
    P[:,0]=k[:,0]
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
    assert min(P.min(),W.min())>0
    def integral(f,step):
        return step*(f.sum()-.5*(f[0]+f[-1]))
    val1=(1/math.sqrt(R[-1,0])+integral(W[-1,:]/np.sqrt(R[-1,:]),dv))
    val2=(1/math.sqrt(R[0,-1])+integral(P[:,-1]/np.sqrt(R[:,-1]),ds))
    X=(z-x)*(h-y)/(R[0,0]*R[-1,-1])
    angle=(np.arange(16384)+.5)*np.pi/32768
    exact=np.mean((1+X*np.sin(angle)**2)**(-.5))/math.sqrt(R[-1,-1])
    return max(abs(val1-exact),abs(val2-exact))


if __name__=='__main__':
    algebra()
    for args in ((.75,.75,.25,0.,0.),(1.7,.45,.25,.6,.15),(.35,.28,.09,0.,0.)):
        errors=[float(impulse(*args,n)) for n in (64,128,256,512)]
        print('rectangle and max errors for two paths',args,errors)
        assert min(np.array(errors[:-1])/errors[1:])>3.96
        assert errors[-1]<1.e-4
    print("Selected comparisons passed.")
