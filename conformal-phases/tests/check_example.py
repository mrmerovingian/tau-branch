"""Exact checks of the field equations and potential. Requires SymPy."""
import sympy as s

K=1+s.sqrt(2)
u,r,q=s.symbols('u r q',real=True)
# u=tan((theta-pi)/2). Coordinates r,u,y,w.
U=1+u**2
C=(u**2-1)/U
S=-2*u/U
L=1-K*C-S
V=L*(C*C-S*S)+3*((C-K)**2-(S-1)**2)
dp2=8/(U*U*L)
coords=(r,u,s.Symbol('y'),s.Symbol('w'))
idx=range(4)
def simp(x):
    return s.cancel(x,extension=s.sqrt(2))


def zero(x):
    assert s.simplify(simp(x))==0,x


def check_metric():
    # Construct g from the coordinate transformation, not curvature formulas.
    J=s.Matrix([r*C,r*S,*coords[2:]]).jacobian(coords)
    g=(J.T*s.diag(-1,1,1,1)*J/(r*L)**2).applyfunc(simp)
    detroot=2*r/U/(r*L)**4
    zero(g.det()+detroot**2)
    inv=g.inv().applyfunc(simp)
    def D(x,k):
        return x.diff(coords[k])
    gamma={}
    for a in idx:
        for b in idx:
            for c in idx:
                gamma[a,b,c]=simp(sum(inv[a,j]*(D(g[j,c],b)+D(g[b,j],c)-D(g[b,c],j))
                                      for j in idx)/2)
    for a in idx:
        for b in range(a+1):
            ric=sum(D(gamma[j,a,b],j)-D(gamma[j,a,j],b)
                    +sum(gamma[j,j,h]*gamma[h,a,b]-gamma[j,b,h]*gamma[h,a,j] for h in idx)
                    for j in idx)
            zero(ric-V*g[a,b]-(dp2 if a==b==1 else 0))
    # (box phi) phi_u via divergence form. No reliance on the Bianchi identity.
    box=sum(D(detroot*inv[j,1],j) for j in idx)*dp2/detroot+inv[1,1]*dp2.diff(u)/2
    zero(box-V.diff(u))
    print('All Einstein components and Klein–Gordon equation verified symbolically.',flush=True)


def potential():
    zero(U*L-s.sqrt(2)*(u+1)*(K-u))
    P=simp(V.diff(u)*U**4/(10*(u-K)))
    assert s.Poly(P,u).degree()==5
    for a,b in [(-1,0),(0,1),(1,K)]:
        Q=simp((1+q)**4*P.diff(u).subs(u,(a+b*q)/(1+q)))
        assert all(x>0 for x in s.Poly(Q,q).all_coeffs())
    assert P.subs(u,-s.Rational(60,1000))<0<P.subs(u,-s.Rational(59,1000))
    zero(V.subs(u,-1)-3*K**2)
    zero(V.subs(u,K))
    # If dphi^2 ~ c du^2/|u-u0| then (phi-phi0)^2 ~ 4 c |u-u0|.
    left=simp((u+1)*dp2).subs(u,-1)
    right=simp((K-u)*dp2).subs(u,K)
    zero(V.diff(u).subs(u,-1)/(2*left)-5*K*K/4)
    zero(V.diff(u).subs(u,K))
    zero(V.diff(u,2).subs(u,K)/(32*right**2)-K**3/64)
    print('Two vacua, a unique barrier and both endpoint expansions verified.',flush=True)


def threshold():
    # Positive square-root branch of F(t,x)=s, s>0.
    h,x=s.symbols('s x',real=True)
    delta=K**2-1
    D=s.sqrt((h+x)**2+delta*x*x)
    T=(D-K*(h+x))/delta
    R=h+x+K*T
    assert s.simplify(s.expand(R**2-T**2-x**2))==0
    assert s.simplify(s.diff(T,h,2)-x**2/D**3)==0
    # The other algebraic root has R<0. K*D>|s+x| for s>0.
    assert s.simplify(K**2*D**2-(h+x)**2-delta*((h+x)**2+K**2*x*x))==0
    a,b=s.diff(T,h),s.diff(T,x)
    derivs=[s.diff(z,v) for z in (a,b) for v in (h,x)]
    for z,expr in zip(derivs,[x*x,-h*x,-h*x,h*h]):
        assert s.simplify(z-expr/D**3)==0
    assert s.simplify(h*a+x*b-T)==0
    assert s.simplify(s.det(s.Matrix([[-a*a,-a*b],[-a*b,1-b*b]]))+a*a)==0
    # Exactly homogeneous energy density in the two normal variables.
    rad,p=s.symbols('rho p',positive=True)
    assert s.simplify(s.diff(rad**(2-p)/(2-p),rad)-rad**(1-p))==0
    assert s.limit((rad**(2-p)-1)/(2-p),p,2)==s.log(rad)
    print('Inverse map, Hessian, determinant and critical exponent verified.',flush=True)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Run without -O. The checks use assertions.')
    threshold()
    potential()
    check_metric()
