"""Rational certification of a fixed source clock under parameter and timing errors."""
from fractions import Fraction as Q
from certify_branch import LOW,HIGH,E,f,sqrt_hi,sqrt_lo,quadrature,add,outward
from transit import save


def proper(a,params,n):
    # t=integral g(s)/(1-s²) ds. Both factors are increasing.
    k,l=params
    end=sqrt_lo(1-1/a)
    step=end/n
    def value(i):
        y=1-(step*i)**2
        return sqrt_lo(4/((1+y+y*y)*(l+(k+l)*y**3)*y*y))
    middle=sum(value(i) for i in range(1,n))
    return step*(value(0)+middle),step*(middle+value(n)+Q(n,10**12))+9*a*Q(1,10**12)


def certify(n=4096):
    station=Q('2.20')
    # The same three root intervals as certify_branch.enclose(robust=True)
    # guarantee positivity throughout [2.14, 2.20]. Enclose the upper bound
    # independently using |f'| < 1 and interval endpoints on a 1e-4 grid.
    assert f(Q('2.053'),*HIGH)>0 and f(Q('2.238'),*HIGH)>0
    assert 2*HIGH[1]*station+HIGH[0]/Q('2.14')**2+4*sum(HIGH)/Q('2.14')**5<1
    assert all(f(Q('2.14')+Q(i,10000),*LOW)<Q('.0019') for i in range(601))
    cap=Q('.002')
    def slope(e,x,rounding):
        v=e*e-x
        return 1/(v+e*rounding(v))
    slow=sqrt_lo(f(station,*HIGH))*(slope(Q(1),0,sqrt_hi)-slope(E,cap,sqrt_lo))
    fast=sqrt_hi(f(station,*LOW))*(slope(Q(1),cap,sqrt_lo)-slope(E,0,sqrt_hi))
    assert 0<slow<fast
    result={}
    for b,launch,left,right in [(0,128,'4.32','4.62'),(1,214,'4.70','5.22')]:
        t0,t1=Q(launch-1,10**6),Q(launch+1,10**6)
        lo,hi=station-t1/slow,station-t0/fast
        assert Q('2.14')<lo<hi<station
        p0=lo*(E*E-1)/(2*E)
        p1=hi*(E*E-1)/(E*sqrt_lo(1-cap)+sqrt_lo(E*E-cap))
        p=p0,p1
        def dist(a):
            return add((quadrature(lo,n,p,HIGH)[0],quadrature(hi,n,p,LOW)[1]),
                       (quadrature(Q(a),n,p,HIGH)[0],quadrature(Q(a),n,p,LOW)[1]))
        prefix='bit'+str(b)+'_'
        result[prefix+'launch']=t0,t1
        result[prefix+'entry']=lo,hi
        result[prefix+'momentum']=p
        before,after=dist(left),dist(right)
        assert before[1]<1<after[0],(b,float(before[1]),float(after[0]))
        result[prefix+'distance_before']=before
        result[prefix+'distance_after']=after
        result[prefix+'arrival']=quadrature(Q(left),n,params=HIGH)[0],quadrature(Q(right),n,params=LOW)[1]
        result[prefix+'proper']=proper(Q(left),HIGH,n)[0],proper(Q(right),LOW,n)[1]
    assert result['bit0_proper'][1]<Q('3.69')<Q('3.74')<result['bit1_proper'][0]
    assert result['bit0_arrival'][1]<Q('1.710')<Q('1.720')<result['bit1_arrival'][0]
    return result


if __name__=='__main__':
    bounds=certify()
    data=[dict(quantity=k,lower=outward(x,False),upper=outward(y,True)) for k,(x,y) in bounds.items()]
    for row in data:
        print(*row.values())
    save('fixed-clock.csv',data)
