"""Independent closed solution, full two-field grids, and cap identities."""
import json
from pathlib import Path
import sys
import numpy as np
import mpmath as mp
import sympy as sp

if not __debug__:
    raise RuntimeError("Do not run the checks with -O")
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'analysis'))
import interior


def algebra():
    r,m,Q,H,t,b,p,A,v = sp.symbols("r m Q H t b p A v",positive=True)
    V = 2*m-r+H*r**3/3-Q**2/r
    assert sp.simplify(-r*sp.diff(V,r)-(r-H*r**3-Q**2/r)) == 0
    C = sp.symbols('c')
    z = -1+p*p/2+C*p
    assert sp.simplify(sp.diff(z,p)*(-z*p)+z*(1+z+p*p/2)) == 0
    d,E,s,h,delta = sp.symbols('d E s h delta')
    drift = h*(sp.exp(-delta)-1)+(s*s-p*p)/2+E
    assert sp.simplify(drift+h*delta-p*(s-p)-
                       ((s-p)**2/2+E+h*(sp.exp(-delta)-1+delta))) == 0
    K = (V+r)/r**3
    assert K.subs({m:1,r:sp.Rational(6,25),Q:sp.Rational(3,5),H:0}) > 36
    assert sp.factor(V.subs({m:sp.Rational(1,3),Q:0,H:1})) == (r-1)**2*(r+2)/3
    assert V.subs({m:sp.Rational(3,16),Q:0,H:1,r:sp.Rational(3,2)}) == 0
    assert sp.cancel(V.subs({m:1,Q:sp.sqrt(3)/2,H:0})+(2*r-1)*(2*r-3)/(4*r))==0
    # Direct Ricci computation for (18), with q=q(s), r=r(s).
    q,th,B = sp.symbols('q theta beta')
    w = sp.Rational(1,2)+C*q-q*q
    g = [-r*r*w,B*B*w/(r*r),r*r,r*r*sp.sin(th)**2]
    def derivative(expr,i):
        if i == 0:
            return w*sp.diff(expr,q)-q*r*sp.diff(expr,r)
        if i == 2:
            return sp.diff(expr,th)
        return sp.S.Zero
    def gamma(i,j,k):
        return sp.factor((int(i==k)*derivative(g[i],j)
                         +int(i==j)*derivative(g[i],k)
                         -int(j==k)*derivative(g[j],i))/(2*g[i]))
    ids = range(4)
    G = [[[gamma(i,j,k) for k in ids] for j in ids] for i in ids]
    for j in ids:
        for k in range(j,4):
            ric = sum(derivative(G[i][j][k],i)-derivative(G[i][j][i],k)
                      +sum(G[i][i][l]*G[l][j][k]-G[i][k][l]*G[l][j][i]
                           for l in ids) for i in ids)
            assert sp.simplify(sp.trigsimp(ric)-int(j==k==0)) == 0
    assert sp.simplify(derivative(B*w*r*r/g[0],0)) == 0
    # Constraints for (10), two scalar components represented by formal products.
    # U=V_x log A, J=Y.W, R=Y.V_x Y + W.V_x W.
    U,J,R=sp.symbols("U J R")
    Ut=-(2+d)*U-d*U+R
    Jt=-(2+2*d)*J-R
    assert sp.expand(Ut+Jt+(2+2*d)*(U+J))==0


def tables():
    js=(ROOT/'assets/interior-data.js').read_text()
    data=json.loads(js.split('=',1)[1].strip().removesuffix(';'))
    opt=np.loadtxt(ROOT/'data/interior-optimum.csv',delimiter=',',skiprows=1)
    assert len(opt)==len(data['opt'])==18
    ref=interior.optimize(384)
    error=np.max(abs(ref[:,2:6]-opt[:,2:6]))
    print('optimum 384/768 max difference',error)
    assert error < 2e-6 and np.max(abs(opt[:,-1]))<1e-10
    mp.mp.dps=55
    errors=[]
    for (lam,k,b,t,p,length,res),line in zip(opt,data['opt']):
        assert [lam,k,b,t,length]==[line[x] for x in ('lam','k','b','T','L')]
        assert max(line['lengths'])<=length+1e-8
        assert abs(np.argmax(line['lengths'])/10-b)<.101
        assert 0<t<np.log((6*k-lam)/(6-lam))/3
        assert length < np.log(2*k)/np.sqrt(6)
        if lam==0:
            def roots(y):
                pf=mp.sqrt(6+6*y)
                c=-pf/3
                b0=-c+mp.sqrt(c*c+4)
                f=lambda u:1/(u*u/2+c*u-1)
                l=mp.quad(f,[pf,b0])
                T=mp.log(pf/b0)-mp.log(y)/2+c*l/2
                return mp.exp(2*T)*(1+1/y)-2*k,b0,T,pf,l
            y0=mp.mpf(1)/(2*k*mp.exp(-2*t)-1)
            y=mp.findroot(lambda u:roots(u)[0],(y0,y0*mp.mpf('1.000001')))
            err=max(abs(float(a)-v) for a,v in zip(roots(y)[1:],(b,t,p,length)))
            errors.append(err)
    print('six analytic comparisons, maximum error',max(errors))
    assert max(errors)<3e-7
    rows=np.loadtxt(ROOT/'data/interior-flow.csv',delimiter=',',skiprows=1).reshape(4,2,49,8)
    grid_errors=[]
    for i,n in enumerate((64,128,256,512)):
        minus,plus=rows[i]
        assert (plus[:,0]==n).all() and (plus[:,1]==1).all()
        assert (minus[:,1]==-1).all()
        assert np.all(plus[:,2]==np.arange(49)/4)
        assert np.array_equal(minus[:,3:5],-plus[:,3:5])
        assert np.array_equal(minus[:,5:],plus[:,5:])
        assert np.min(plus[:,4])>=1.2*np.cos(np.pi/8)**8*6/11
        if i:
            grid_errors.append(np.max(abs(plus[:,3:6]-rows[i-1,1,:,3:6])))
    assert np.max(rows[-1,:,:,6:])<1e-9
    assert np.all(np.array(grid_errors[:-1])/grid_errors[1:]>12)
    print('central differences and max constraints',grid_errors,rows[-1,1,:,6:].max(axis=0))
    flow=np.array(data['flow'])
    assert flow.shape==(49,3,128)
    assert np.max(abs(flow[:,:,64]-rows[-1,1,:,3:6]))<6e-10
    states,_=interior.cylinder(512,-1)
    assert np.max(abs(states[:,[3,5,0],::4]-flow*np.array([-1,-1,1])[None,:,None]))<6e-10
    print('8 runs, 392 snapshots, negative sign evolution and graph match')


if __name__ == '__main__':
    algebra()
    tables()
