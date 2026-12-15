"""Verify the spatially flat Bianchi I reduction and coefficient in phase-memory.md."""
import sympy as sp

t, x, y, z = coord = sp.symbols("t x y z",real=True)
a = [sp.Function("a"+str(i))(t) for i in range(1,4)]
d = range(4)
g = sp.diag(-1,*(u**2 for u in a))
L = {(k,i,j):(g[k,j].diff(coord[i])+g[k,i].diff(coord[j])
                 -g[i,j].diff(coord[k]))/(2*g[k,k]) for k in d for i in d for j in d}
R = sp.Matrix(4,4,lambda i,j:sp.simplify(sum(
    L[k,i,j].diff(coord[k])-L[k,i,k].diff(coord[j])
    +sum(L[k,k,l]*L[l,i,j]-L[k,j,l]*L[l,i,k] for l in d) for k in d)))
Hi = [u.diff(t)/u for u in a]
H = sum(Hi)/3
shear = sum((h-H)**2 for h in Hi)/2
V = sum(R[i,i]/g[i,i] for i in (1,2,3))/3
v2 = R[0,0]+V

def zero(e):
    assert sp.cancel(e)==0, e

for i in d:
    for j in d:
        if i!=j:
            zero(R[i,j])
for i,h in enumerate(Hi,1):
    zero(R[i,i]/g[i,i] - h.diff(t)-3*H*h)
    zero(R[i,i]/g[i,i] - V - (h-H).diff(t)-3*H*(h-H))
zero(3*H**2-v2/2-V-shear)
zero(H.diff(t)+v2/2+shear)
zero(shear.diff(t)+6*H*shear-sum((h-H)*(R[i,i]/g[i,i]-V)
                                    for i,h in enumerate(Hi,1)))
print("All Ricci components, average expansion and shear: OK")

b = sp.Function('b')(t)
v = sp.Function('v')(t)
h = b.diff(t)/b
q = b**sp.Rational(3,2)*v
ddV = sp.Symbol('ddV')
zero((q.diff(t,2)-(9*h**2/4-3*h.diff(t)/2-ddV)*q)/b**sp.Rational(3,2)
     - (v.diff(t,2)+3*h*v.diff(t)+(3*h.diff(t)+ddV)*v))
p = sp.Symbol("p",positive=True)
moment = (1/(2*p) - 1/(2*p+1))*p**2/2
zero(moment-1/(4*(2+1/p)))
T = sp.Symbol("T",positive=True)
slow = 1/(16*(1+T))
fast = sp.exp(-6*T)/8
zero(slow.diff(T,2) - sp.diff(1/sp.sqrt(1+T),T)**2/2)
zero(fast.diff(T,2) - sp.diff(sp.exp(-3*T),T)**2/2)
print("Velocity equation, slow power and exact moment coefficients: OK")
