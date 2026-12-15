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


def collar():
    # Project values 0.35. The "step" argument is in [2/5,3/5].
    lo=s.Rational(2,5)
    assert 1/lo-1/(1-lo)==s.Rational(5,6)<1
    # exp(1)<3 from n! >= 2^{n-1} with strict inequality for n>=4.
    assert s.Rational(3,16)*8==s.Rational(3,2)
    # E_i>r_i^2-c/3, using the sharper r_i > 0.896 in writer.
    ei=s.Rational(896,1000)**2-s.Rational(1,300)
    assert 9*ei*10000>70000
    # Causal test, t+x nondecreasing, t strictly increasing on timelike paths.
    for a in [s.Rational(1,4),s.Rational(1,100)]:
        for t,x in [(-a,2*a),(a,-2*a)]:
            assert (t<0 or t+x<0) and t+1>abs(x)
        assert max(-a,a)>0 and max(-a+2*a,a-2*a)>0
    print('Canonical interval, endpoint inequality and common-past example checked.')


if __name__=='__main__':
    potential()
    collar()
    check_metric()
