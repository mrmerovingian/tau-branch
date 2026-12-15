"""Independent rational checks for clock timing, cone support and error budgets."""
import csv
from fractions import Fraction as Q
from pathlib import Path

D=Path(__file__).resolve().parents[1]/'data'
with (D/'paired-readout.csv').open() as f:
    rows=list(csv.DictReader(f))
assert len(rows)==137
L=Q(999,1000)
h=Q(1,512)
t0,t1=Q(31,32),Q(33,32)
s0,s1=Q(5,4),Q(23,16)
j0=Q(9,8)
width=Q(1,32)
# Receiver and comparison boxes lie inside the late tube. The clocks
# have a positive gap to the cutoff. Mass-subtracted kernels stay positive.
assert h*Q(3,2)<Q('.005') and Q(15,16)*h<Q('.002')
assert (Q(3,2)*h)**2<2*(1-L)
assert L*t0/j0==Q(86025,100000)
assert Q(3,2)<2*L**2
assert Q('.263')+2*h<Q('.27')
# More precise tube for the late cones |x|<2, hence sin(xi)>.12.
assert Q('.126')-2*h>Q('.122') and Q('.122')-Q('.122')**3/6>Q('.12')
assert t0-(-Q(1,8)+width)>1
assert t0>Q(30,32) and t0>Q(15,16) and t1<Q(17,16)
assert Q(12,4)/(L*t0)**2<4  # bound on |(2BD)'|
assert (1-2*Q('.297'))/(1-Q('.297'))/2>Q('.28')
assert Q(18,23)**2+(Q('.27')*Q(8,23))**2<Q('.8')**2
assert h*(Q('.854')-Q('.56'))+Q(4,5)<Q('.801')
assert 1/(2*Q('.86')*(1-Q('.297'))*(1-Q('.801')))<Q('4.2')
assert Q('.12')/(4*Q(23,16)*h)>10
assert Q('4.2')*h/10<Q('.001')
assert L*Q(31,92)>Q('.33')+Q('.001')/3
# W1 is symmetric, with unit middle and two complementary ramps.
assert Q(1,16)+2*Q(1,16)/2==Q(1,8)
# Compare the convex tangent evaluated on a rational partition. Each
# pair of reflected points has mean at the gate centre.
mid=(s0+s1)/2
for j in range(193):
    y=s0+(s1-s0)*j/192
    assert 1/y**2 >= 1/mid**2-2*(y-mid)/mid**3

def cum(z):
    return Q(7,25)*max(0,Q(3,4)-max(Q(1,4),z))

prev=0
for i,row in enumerate(rows,96):
    x=Q(i,256)
    assert x==Q(row['x'])
    # Intersection of characteristic intervals by taking extrema over
    # the four readout corners at both ends of W1.
    segments=[(s-y, 2*w-s-y) for y in (x-width,x+width)
              for s in (t0,t1) for w in (s0,s1)]
    a=max(u for u,_ in segments)
    b=min(Q(3,4),min(v for _,v in segments))
    assert 0<a<b<=Q(3,4)
    assert a==Q(row['front_lo']) and b==Q(row['front_hi'])
    nodes=sorted({a,b,max(a,min(b,Q(1,4)))})
    area=sum((cum(k)+cum(l))*(l-k)/2 for k,l in zip(nodes,nodes[1:]))
    assert abs(area-Q(row['integral']))<Q('1e-16')
    d=t0*L*h*h/Q('.27') * (area/4) * (Q(1,8)/mid**2)
    assert abs(d-Q(row['d']))<Q('1e-23')
    for key,c in (('v_signal',x),('v_ref',-Q(1,8))):
        v=max(abs(y-Q(3,8))/(s-Q(1,4)) for y in (c-width,c+width) for s in (t0,t1))
        assert v<Q(4,5) and abs(v-Q(row[key]))<Q('1e-15')
    count=int(row['base'])
    assert count>prev and int(row['budget'])==count-8000
    prev=count
    # The omitted terms increase monotonically with the inhomogeneity.
    eps=Q('2e-10')
    assert count<Q(10**12)*2*(Q('.86025')-eps)*d - 16*eps**2*10**12
    assert count==int(Q('1.7198')*d*10**12)-1
    for skew,jitter in [(0,0),(0,20),(10,10),(20,0),(20,20)]:
        e,k=Q(skew,10**11),Q(jitter,10**11)
        assert Q(count-640*skew-160*jitter,10**12)<2*(Q('.86025')-e)*d-16*e*(4+e)-16*k
assert int(rows[-1]['base'])==16858 and int(rows[-1]['budget'])==8858
assert min(Q(r['x']) for r in rows if int(r['budget'])>0)==Q(11,16)
print(len(rows),'positions, clock and front bounds OK, nominal margin',rows[-1]['budget'])
