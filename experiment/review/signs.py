"""QF_NRA checks for finite polynomial steps only. Use z3-solver 4.15.4.0."""
import z3 as z
if not __debug__:
    raise SystemExit("Run without -O")
x,a,b,y,F,C,S,V,W,p,d,f,h,K,J,c,r,ru,rv,M=z.Reals("x a b y F C S V W p d f h K J c r ru rv M")
def check(label, clauses, want=z.unsat):
    solver=z.SolverFor("QF_NRA")
    solver.set(timeout=15000)
    solver.add(*clauses)
    got=solver.check()
    assert got==want, (label,got)
    print(label,got,solver.model() if got==z.sat else '')
domain=[0<x,x<=1,a>0,b>0,a*a+a*b+b*b<3]
check('A3 impossible violation',domain+[a>=x*b,b*b*(1+x+x*x)>=3])
check('control without past constraint',domain+[a<x*b,b*b*(1+x+x*x)>=3],z.sat)
check('b>=1 forces a<1',domain+[b>=1,a>=1])
check('no loss at comparison cut', [F>0,C>0,W>0,p*C-V*F>0,W*V+d*C>=0,W*p+d*F<=0])
check('strict slope necessary for strict Wronskian argument', [F>0,C>0,W>0,p*C-V*F==0,W*V+d*C==0,W*p+d*F<=0,d>0],z.sat)
check('tangent at prospective past zero', [d>0, W==1-d*y, W>0, d*h==1, F+(h-y)*p>=0, W*p+d*F<0])
check('quadratic lower bound', [V>0,y>0,K>=0,K*y*y<=2, V*y*(12-K*y*y)<=0])
check('existence of transverse sign pair', [J<1,K==(1-J)/2,z.Or(K<=0,K+J-1>=0)])
check('mass on expanding unit level', [r==1,ru>0,rv>0,c>0,6*c*M==r*(3-r*r)*c+6*r*ru*rv,3*M<=1])
check('control without second expansion sign', [r==1,ru>0,rv<0,c>0,6*c*M==r*(3-r*r)*c+6*r*ru*rv,3*M<=1,M>0],z.sat)
check('inner gluing sign', [a>0,b>0,a*a+a*b+b*b<3,a*a+2*a*b+4*b*b>=12])
print('Z3', z.get_version_string())
