"""Rational polynomial identities, sign certificates and independent integration of the ray."""
import csv
import sys
from fractions import Fraction as Q
from math import comb, sqrt, isclose
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from analysis.braiding import certify, coefficients, S


def identities(s):
    F,P,B,T = coefficients(s)
    K = s/2+2*s**2/3+13*s**3/10+3*s**4/7-4*s**5/3
    Kx = 1+8*s/3+39*s*s/5+24*s**3/7-40*s**4/3
    Kxx = Q(16,3)+156*s/5+144*s*s/7-320*s**3/3
    # Products with factors of sqrt(6) cancelled explicitly.
    g2 = Q(2,3)*(1+7*s)**2
    assert Kx-s*F*(1+7*s) == T
    assert s*T-K == s*F**2/2
    assert F+s*(1+7*s) == B
    assert T+2*s*(175-42*s-495*s*s+280*s**3)/105 == F*P
    assert B == P-2*s*(1-4*s)
    D = Kx+s*Kxx-2*s*F*(1+14*s)+3*s*s*g2/2
    assert D == B*P
    NP = (Kx-4*s*F*(1+7*s)/3-s*s*g2/2)*P+2*s*T*(1+14*s)
    assert 3*NP == num(s)
    assert (1+3*s-10*s*s) == P-s*(1+7*s)
    assert B*B-F*B == s*B*(1+7*s)
    assert s*Kx-K == s/2+2*s**2+13*s**3/2+3*s**4-12*s**5


def num(x):
    f,p,b,t = coefficients(x)
    return 3*(1+6*x+25*x*x)*t-b*(b-f)*p


def den(x):
    _,p,b,_ = coefficients(x)
    return 3*b*p*p


def bernstein(f,x,y,n=6):
    # Exact Newton interpolation on the uniform grid in u=(s-x)/(y-x).
    values = [f(x+Q(j,n)*(y-x)) for j in range(n+1)]
    power = [Q(0)]*(n+1)
    basis = [Q(1)]
    for k in range(n+1):
        for j,b in enumerate(basis):
            power[j] += values[0]*b
        basis = [(n*a-k*b)/(k+1) for a,b in zip([0]+basis,basis+[0])]
        values = [b-a for a,b in zip(values,values[1:])]
    assert sum(a*Q(1,11)**j for j,a in enumerate(power)) == f(x+(y-x)/11)
    return [sum(power[j]*Q(comb(k,j),comb(n,j)) for j in range(k+1)) for k in range(n+1)]


def positive(f,x,y,n=12):
    grid = [x+Q(k,n)*(y-x) for k in range(n+1)]
    return all(min(bernstein(f,l,r))>0 for l,r in zip(grid,grid[1:]))


def signs():
    # All polynomial equalities have degree <= 6, so seven or more distinct roots suffice.
    for j in range(12):
        identities(Q(j,7))
    a,b,c = Q(0),Q(13,10),Q(31,20)
    assert positive(lambda x:coefficients(x)[3],a,c)
    assert positive(num,a,c,32)
    assert positive(lambda x:100*num(x)-7*den(x),a,b,32)
    assert positive(lambda x:49*den(x)-50*num(x),Q(1,100),b,32)
    critical = lambda x:den(x)-num(x)
    assert bernstein(critical,a,b)[0]==0
    assert min(bernstein(critical,a,Q(1,100))[1:])>0
    left,right = Q(134954,100000), Q(134955,100000)
    assert critical(left)>0>critical(right)
    series = bernstein(critical,b,c)
    assert all(l>r for l,r in zip(series,series[1:]))
    assert num(Q(1))/den(Q(1))==Q(8,35)
    assert Q(18,19)*Q(248,100)**2*(Q(874,100)-Q(1,10000))/(16*Q(105,100))>Q(303,100)
    # Taper out to a Schwarzschild end. ln(1+x) < x.
    radius = Q(92,10)*Q(249,100)+Q(1,2)
    high = Q(4123,10**5)+Q(142,10**6)+Q(3,2)*Q(874,10**6)/44
    assert radius*high < Q(97,100)


def graph():
    with (ROOT/'data/braiding.csv').open() as f:
        data = [dict((k,float(v)) for k,v in r.items()) for r in csv.DictReader(f)]
    assert len(data)==1291
    t = dr = 0.
    previous = None
    for j,row in enumerate(reversed(data)):
        s = (1300-j)/1000
        assert s == row['s']
        if j:
            for k in range(20):
                u = s + k/20000
                for x,w in ((u,1),(u+1/40000,4),(u+1/20000,1)):
                    P = 1+4*x-3*x*x
                    J = sqrt(x)*(1+5*x/3-x*x/5-11*x**3/7+2*x**4/3)
                    dt = w*P/(120000*sqrt(6)*x*J)
                    t += dt
                    dr += dt*(105*J/164)**(1/3)
        assert abs(row['t']-(data[-1]['t']-t)) < 2e-9
        assert abs(row['r']-(4+dr)) < 2e-9
        H = -sqrt(s/6)*(1-s)*(1+2*s)
        a = row['a']
        assert abs(a**3*sqrt(s)*coefficients(s)[3]-164/105)<1e-12
        assert abs(row['H']-H)<1e-14
        assert abs(row['R']-a*row['r'])<1e-12
        assert abs(row['HR']-row['R']*H)<1e-12
        assert abs(row['cs2']-num(s)/den(s))<1e-13
        assert abs(2*row['Hdot']+s*(1+3*s-10*s*s)*coefficients(s)[3]/coefficients(s)[1])<1e-12
        if previous:
            assert previous['t']>row['t'] and previous['r']<row['r']
        previous = row
    assert data[990]['a']==1 and data[990]['t']==0
    assert isclose(data[990]['Hdot'],82/35)


if __name__=='__main__':
    signs()
    proof = certify()
    assert proof['potential'].hi < S
    for name,lo,hi in [('distance',4749,4754),('after',113,114)]:
        assert lo*S < 1000*proof[name].lo <= 1000*proof[name].hi < hi*S
    # Independent continuity margins for the moving detector and the annulus.
    assert 4*S+105*proof['distance'].hi//100 < 92*S//10
    assert proof['HR_0'].lo>-9*S//10 and proof['HR_1'].hi<-14*S//10
    assert proof['HR_3'].lo>2*S
    assert (Q(10098,10000)**2)/600 < Q(4123,100000)**2
    assert Q(2,3)*(Q(1,6000)+Q(7,10**6))**2 < Q(142,10**6)**2
    assert Q(2,3)*(Q(107,100000))**2 < Q(874,10**6)**2
    graph()
    print('Exact field identities, Bernstein signs, cone crossing, taper, 12288 interval cells and 1291 plotted states OK.')
