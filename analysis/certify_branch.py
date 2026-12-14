"""Outward rational enclosures for the two causal windows. No binary floats in bounds."""
from fractions import Fraction as Q
from math import isqrt
from transit import save

S=10**12
K=Q('1.8078')
L=Q('.05317')
C=K+L
E=Q('1.34')
LOW=(Q('1.8077'),Q('.05316'))
HIGH=(Q('1.8079'),Q('.05318'))


def f(x,k=K,l=L):
    return 1-l*x*x-k/x+(k+l)/x**4


def sqrt_lo(x):
    i=isqrt(x.numerator*S*S//x.denominator)
    assert i*i*x.denominator<=S*S*x.numerator<(i+1)**2*x.denominator
    return Q(i,S)


def sqrt_hi(x):
    return sqrt_lo(x)+Q(1,S)


def p_bounds(entry,params):
    y=entry*(E*E-1)
    u=1-f(entry,*params)
    v=E*E-f(entry,*params)
    return y/(E*sqrt_hi(u)+sqrt_hi(v)),y/(E*sqrt_lo(u)+sqrt_lo(v))


def quadrature(a,n=4096,p=None,params=(K,L)):
    k,l=params
    # Integrate to floor(sqrt(1-1/a)); add one sliver on the right.
    end=Q(1) if a is None else sqrt_lo(1-1/a)
    step=end/n
    left=right=0
    for i in range(n+1):
        y=1-(i*step)**2
        light=sqrt_lo(4/((1+y+y*y)*(l+(k+l)*y**3)))
        lo=int(light*S)
        hi=lo+1
        wlo=whi=S
        if p is not None:
            u,vv=(v*y for v in p)
            wlo=int(S*sqrt_lo(u*u/(1+u*u)))
            whi=int(S*sqrt_hi(vv*vv/(1+vv*vv)))
        if i:
            left+=prev_lo*wlo
            right+=hi*prev_whi
        prev_lo,prev_whi=lo,whi
    # The light integrand is at most 2/sqrt(L) < 9; the massive factor <= 1.
    assert 4<81*l
    return left*step/(S*S),right*step/(S*S)+Q(9,S)


def add(x,y):
    return x[0]+y[0],x[1]+y[1]


def enclose(n=4096,robust=False):
    low,high=(LOW,HIGH) if robust else ((K,L),(K,L))
    # Three sign changes exhaust the three positive roots by Descartes' rule.
    intervals=[('1.830','1.831'),('2.039','2.040'),('2.247','2.248')]
    if robust:intervals=[('1.825','1.836'),('2.027','2.053'),('2.238','2.256')]
    for i,(l,r) in enumerate(intervals):
        left,right=(high,low) if i%2==0 else (low,high)
        assert (-1)**i*f(Q(l),*left)>0>(-1)**i*f(Q(r),*right)
    def interval(a,b):
        return (quadrature(Q(a) if a else None,n,params=high)[0],
                quadrature(Q(b) if b else None,n,params=low)[1])
    results=dict(eta_h=interval(*intervals[0]),future=interval(None,None),
                 shell=interval('4.60','4.80'))
    # On 2.15..2.17 the static lapse obeys 0<f<0.002. Use a fine grid
    # and a derivative bound, not the sample values alone.
    step=Q('.0001')
    assert 2*high[1]*Q('2.17')+high[0]/Q('2.15')**2+4*sum(high)/Q('2.15')**5<1
    assert all(0<f(Q('2.15')+i*step,*high)<=f(Q('2.15')+i*step,*low)<Q('.002')-step for i in range(201))
    def grad(e,y):
        a=e*e-y
        return 1/(a+e*sqrt_hi(a)),1/(a+e*sqrt_lo(a))
    results['delay']=(Q('.02')*(grad(Q(1),0)[0]-grad(E,Q('.002'))[1]),
                      Q('.02')*(grad(Q(1),Q('.002'))[1]-grad(E,0)[0]))
    for b,(entry,x0,x1) in enumerate([('2.17','4.43','4.50'),('2.15','4.86','4.95')]):
        entry=Q(entry)
        def travel(x,params):
            p=p_bounds(entry,params)
            return add(quadrature(entry,n,p,params),quadrature(Q(x),n,p,params))
        before=(travel(x0,high)[0],travel(x0,low)[1])
        after=(travel(x1,high)[0],travel(x1,low)[1])
        assert before[1]<1<after[0]
        results['distance_before_'+str(b)]=before
        results['distance_after_'+str(b)]=after
        results['arrival_'+str(b)]=interval(x0,x1)
    begin=results['future'][1]-Q('.985')*Q('.95')
    end=results['eta_h'][0]+Q('.985')*Q('.95')
    assert begin<results['shell'][0] and results['shell'][1]<end
    assert results['future'][1]-1<results['arrival_0'][0]
    assert results['arrival_0'][1]<Q('1.715')<results['arrival_1'][0]
    assert results['arrival_1'][1]<results['eta_h'][0]+1
    return results


def outward(q,upper):
    n=10**7
    v=-((-q*n)//1) if upper else q*n//1
    return str(v//n)+'.'+str(v%n).zfill(7)


if __name__=='__main__':
    bounds=enclose()
    bounds.update({"box_"+key:r for key,r in enclose(robust=True).items()})
    table=[dict(quantity=k,lower=outward(x,False),upper=outward(y,True))
           for k,(x,y) in bounds.items()]
    save('branch-bounds.csv',table)
    for r in table:
        print(*r.values())
