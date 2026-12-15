"""Two compact spline tests of the central quantum inequality. Pure stdlib."""
import csv
from fractions import Fraction as F
from pathlib import Path

if __package__:
    from .quantum import Box, ONE, PI, S
else:
    from quantum import Box, ONE, PI, S

ROOT = Path(__file__).resolve().parents[1]
ZERO = 0*ONE
N = 80000
# Centers: eta = -0.15, -0.13, ..., 0.45. Only the coefficient at .25 differs.
WEIGHTS = (186,491,945,1446,1981,2573,2961,3446,3957,4502,5066,5643,6224,
           6798,7358,7894,8398,8858,9279,9601,10000,8162,6523,4966,3613,
           2482,1590,928,474,194,51)
OFFSETS = (-35,35)


def coefficients(delta):
    """Numerators over 60,000 in x = (eta-left)/.02 on each knot span."""
    w = [0]*3+list(WEIGHTS)+[0]*3
    w[23] += delta
    for i in range(34):
        a,b,c,d = w[i:i+4]
        yield (a+4*b+c, 3*(c-a), 3*(a-2*b+c), -a+3*b-3*c+d)


def cost(polys):
    def square_integral(p):
        return sum(F(a*b,i+j+1) for i,a in enumerate(p) for j,b in enumerate(p))
    total = F(0)
    for p in polys:
        for factor in (F(9,16), -F(5,2), 1):
            total += factor*square_integral(p)
            p = [50*i*a for i,a in enumerate(p) if i]
    total /= 50 * 60000**2
    return ONE*total.numerator/total.denominator


def jet(p,x):
    a,b,c,d = p
    return (((x*d+c)*x+b)*x+a)/60000, ((x*(3*d)+2*c)*x+b)/1200, (x*(6*d)+2*c)/24


def gate(i,m):
    """Increasing step and derivative on [0,1], evaluated at i/m."""
    if i<=0:
        return ZERO,ZERO
    if i>=m:
        return ONE,ZERO
    a,b = i,m-i
    v = (-abs(a-b)*m*ONE/(a*b)).exp()
    y = v/(1+v)
    slope = v/(1+v).sq() * (m*m*(a*a+b*b))/(a*a*b*b)
    return (y if a<=b else 1-y),slope


def profile(j,n,past):
    # P=|C|. On either arm dC/deta = -dP/d|eta|.
    if past:
        i = min(j-4*n//100,14*n//100-j)
        s,d = gate(i,n//50)
        return 11*s/10, (55 if j>=9*n//100 else -55)*d
    s,d = gate(j-23*n//100,n//25)
    return 7*s/2, -175*d/2


def span(x,y):
    return Box(min(x.lo,y.lo),max(x.hi,y.hi))


def cells(n,past):
    assert n%1000==0
    r,b = ONE,ZERO
    x,y = profile(0,n,past)
    for j in range((19 if past else 49)*n//100):
        xx,yy = profile(j+1,n,past)
        p,dc = span(x,xx),span(y,yy)
        x,y = xx,yy
        # Bootstrap r decreasing, |B| increasing until a hypothetical zero.
        v = (n*b+r)/(n-p)
        w = r-(p*r+v)/n
        assert 0<w.lo<=r.lo and r.hi<=S and 0<=b.lo<=v.hi
        R,U = Box(w.lo,r.hi),Box(b.lo,v.hi)
        H = U+p*R
        D = -R.sq()*(dc+p.sq()+R.sq().sq()/100)
        yield -1-j if past else j,R,(-H if past else H),D
        # Tighten enclosures using monotonicity of f(r)=r-r^5/100.
        def f(z):
            return z-z.sq().sq()*z/100
        g = Box(f(Box(R.lo,R.lo)).lo,f(Box(R.hi,R.hi)).hi)
        r,b = r-H/n,b+(g+p*U)/n


def summand(geo,window):
    r,h,d = geo
    u,v,w = window
    r2,h2 = r.sq(),h.sq()
    e = h2+r2
    a4 = ONE/r2.sq()
    scalar = 6*(2*e+d)
    U = u.sq()
    L = a4*d*U
    bracket = 2*r2*(v.sq()+u*w)+12*r*h*u*v+(12*h2+4*r2+6*d)*U
    return L,L*e,-a4*scalar*bracket/3


def proof(n=N):
    polys = [list(coefficients(delta)) for delta in OFFSETS]
    totals = [[ZERO]*3 for _ in polys]
    width = n//50
    for past in (True,False):
        for j,*geo in cells(n,past):
            k,l = divmod(j+19*n//100,width)
            x = Box(l*S,(l+1)*S)/width
            values = None
            for table,total in zip(polys,totals):
                if values is None or 20<=k<24:
                    values = summand(geo,jet(table[k],x))
                for i,v in enumerate(values):
                    total[i] += v
    out = []
    for p,t in zip(polys,totals):
        d,j,k = (v/n for v in t)
        q = cost(p)
        out.append(dict(D=d,J=j,P=k,Q=q))
    a,b = out
    assert a['P'].hi<0<b['P'].lo
    d,j,q = (b['P']*a[key]-a['P']*b[key] for key in ('D','J','Q'))
    assert d.lo>0 and j.lo>0 and q.lo>0
    lower = 3*PI*d/2/(q+31*j/60)
    # For the combined bound use the correlation of the exact mixing weights.
    ratios = [3*PI*o['D']/2/(o['Q']+31*o['J']/60) for o in out]
    assert all(o['D'].lo>0 and o['J'].lo>0 for o in out)
    lo = max(0, S*(-a['P'].hi)//(b['P'].hi-a['P'].hi))
    hi = min(S, -(-S*(-a['P'].lo)//(b['P'].lo-a['P'].lo)))
    weight = Box(lo,hi)  # fraction of test B
    def blend(key):
        return a[key]+weight*(b[key]-a[key])
    bound = 3*PI*blend('D')/2/(blend('Q')+31*blend('J')/60)
    bound = Box(max(lower.lo,bound.lo,min(r.lo for r in ratios)),
                min(lower.hi,bound.hi,max(r.hi for r in ratios)))
    return dict(A=a,B=b,mix=dict(weightB=weight,bound=bound))


def write(cert):
    with (ROOT/'data/vacuum.csv').open('w',newline='') as f:
        wr=csv.writer(f,lineterminator='\n')
        wr.writerow(('sample','key','lo','hi','integer_lo','integer_hi'))
        for sample,t in cert.items():
            for key,val in t.items():
                wr.writerow((sample,key,*val.pretty(),val.lo,val.hi))
    with (ROOT/'data/vacuum-window.csv').open('w',newline='') as f:
        wr=csv.writer(f,lineterminator='\n')
        wr.writerow(('eta','A','B'))
        pp=[list(coefficients(offset)) for offset in OFFSETS]
        for i in range(681):
            k=min(i//20,33)
            wr.writerow(( (i-190)/1000, *(jet(p[k],(i-20*k)/20)[0] for p in pp)))


if __name__=='__main__':
    result = proof()
    for group,values in result.items():
        print(group,{k:v.pretty() for k,v in values.items()})
    write(result)
