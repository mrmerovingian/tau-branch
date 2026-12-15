"""Check a family with two spacelike faces independently of check_example.py."""
import sympy as sp

k, u = sp.symbols('k u', real=True)
U = 1 + u**2
C, S = (u**2-1)/U, -2*u/U
L = 1-k*C-S
V = L*(C*C-S*S) + 3*((C-k)**2-(S-1)**2)
end = (k+1)/(k-1)
def eq(a, b):
    assert sp.cancel(a-b) == 0, (a,b)

def main():
    if not __debug__:
        raise RuntimeError('Run without -O.')
    eq(U*L, (u+1)*(k-1)*(end-u))
    eq(V.subs(u,-1),3*k*k)
    eq(V.subs(u,end),3*k*k*(1-8*k*k/(k*k+1)**2))
    eq(V.diff(u).subs(u,-1),5*k)
    eq(V.diff(u).subs(u,end),-5*k*(k-1)**2*((k*k+1)**2-8*k*k)/(k*k+1)**3)
    eq(V.subs({k:3,u:2}),sp.Rational(189,25))
    eq(V.subs({k:3,u:-1}),27)
    # Endpoint Hessian of V as a function of the canonical scalar.
    # (psi-psi0)^2 = 32 (u-u0)/[(1+u0^2)^2 L_u(u0)] + higher order.
    for u0 in (-1,end):
        eq(((1+u*u)**2*V.diff(u)*L.diff(u)/16-5*V/12).subs(u,u0), 0)
    # General inverse map rather than one fixed k.
    t,x=sp.symbols('s x',real=True)
    D=sp.sqrt((t+x)**2+(k*k-1)*x*x)
    T=(D-k*(t+x))/(k*k-1)
    eq((t+x+k*T)**2,T*T+x*x)
    for term in sp.hessian(T,(t,x))*D**3-sp.Matrix([[x*x,-t*x],[-t*x,t*t]]):
        eq(term,0)
    # Independent flat-coordinate differentiation, r suppressed by homogeneity.
    # A degree-d scalar r^d A(theta) produces r^(d-1) times the following.
    def partial(A, degree):
        dot = A.diff(u)*U/2
        return sp.Matrix([sp.cancel(degree*C*A-S*dot),sp.cancel(degree*S*A+C*dot)])
    dF = partial(L, 1)
    dt = sp.Matrix([-S, C])
    hess = sp.Matrix.hstack(*(partial(a,0) for a in dF))
    eta = sp.diag(-1,1)
    for term in hess - dt*dt.T:
        eq(term,0)
    box = (eta*hess).trace()
    norm = (dF.T*eta*dF)[0]
    eq(L*box-3*norm,V)
    # (box_g phi)*phi_theta from divergence form and phi_theta^2=2/L.
    p2 = 2/L
    normtheta = (dt.T*eta*dt)[0]
    boxtheta = sum(eta[i,i]*partial(dt[i],-1)[i] for i in range(2))
    eq(L**2*(p2*boxtheta+U*p2.diff(u)*normtheta/4)
       -2*L*p2*(dF.T*eta*dt)[0],U*V.diff(u)/2)
    # Classification of the limiting faces.
    eq(norm.subs(u,-1),-k*k)
    eq(norm.subs(u,end), -k*k*(1-8*k*k/(k*k+1)**2))
    print('General k: curvature terms, wave equation, face types and endpoint slopes OK.')

if __name__=='__main__':
    main()
