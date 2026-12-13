"""Independent checks for the conditional bounds in 0.13. Use Python 3.10+."""
from fractions import Fraction as Q
import math
import csv

from check_bit import eta_bounds, root_interval
from check_scatter import table, transfer, ROOT
from transfer import enclosure, geometry
import coherent


def eta_at(r,n):
    x,y=root_interval(r**3-1,2)
    return eta_bounds(x,n)[0],eta_bounds(y,n)[1]


def origin():
    # Rational enclosures, independent of the surface solver.
    a,b=geometry()
    assert Q('1.683907')<b.l<b.r<Q('1.683908')
    assert eta_at(Q(2),32)[1]<Q('.96') and eta_at(Q('2.5'),32)[0]>Q('1.04')
    for root,lo,hi in [(a,'.6020','.60215'),(b,'.7145','.7147')]:
        # Directed rounding at both endpoints of the root interval.
        x=eta_bounds(root_interval(root.l**3-1,2)[0],8192)[0]
        y=eta_bounds(root_interval(root.r**3-1,2)[1],8192)[1]
        assert Q(lo)<x<y<Q(hi)
    with (ROOT/'data/scatter-source.csv').open() as stream:
        rows=[(int(r['N']),Q(r['eta']),Q(r['psi'])) for r in csv.DictReader(stream)]
    for n in (800,1200,1600):
        path=[(eta,s) for m,eta,s in rows if n==m]
        k=next(j for j,r in enumerate(path) if r[0]>=Q('-.7147'))-1
        end=next(j for j,r in enumerate(path) if r[0]>=Q('-.7145'))
        assert all(abs(s)<Q('1.91e-18') for eta,s in path[:end+1])
        assert all(s>Q('1.88e-18') for eta,s in path[k:end+1])
    assert Q('1.88e-18')-Q('.79')*Q('1.91e-18')>Q('3.71e-19')
    # Taylor lower bound for exp(-1/3), used on the middle half of the sheet.
    signal=Q(1)-Q(1,3)+Q(1,18)-Q(1,162)
    assert Q('.00385')*Q('.04')*2/Q('.12')*signal*Q('1e-6')>Q('1.83e-9')
    for moment,limit in [('1.83e-9','8.8e-8'),('3.71e-19','1.7e-17')]:
        assert 8*Q('2.13')*Q(moment)*b.l**2>Q(limit)
    # At u=.77 the entire packet arrives before the incoming characteristic.
    assert 2*Q('.77')+Q('.04')<Q('1.6020')<Q('1.60215')<2*Q('.88')-Q('.04')
    print('Surface data, moments and causal endpoints OK')


def transmission():
    lower,upper=Q(0),Q(1)
    with (ROOT/'data/transfer.csv').open() as f:
        rows=list(csv.DictReader(f))
    assert [int(r['degree']) for r in rows]==[32,56,80]
    for row in rows:
        interval,defect,crude=enclosure(int(row['degree']))
        l,r=Q(row['lower']),Q(row['upper'])
        assert lower<l<=interval.l<=interval.r<=r<upper
        assert Q('.012')<Q(row['crude_lower'])<=crude<l
        assert 0<defect<=Q(row['defect_upper'])
        lower,upper=l,r
    assert upper-lower<=Q('1e-21')
    ref=float(lower)
    errors=[abs(transfer(h)-ref) for h in (.2,.1,.05)]
    assert errors[-1]<2e-15 and max(errors)<1e-12
    data=table('long-tail')
    assert len(data)==546
    for model in ('directed','sheet'):
        ends=[]
        for h in (.2,.1,.05):
            points=[r for r in data if r['model']==model and r['h']==h]
            assert [r['v'] for r in points]==list(range(1000,10001,100))
            assert all(0<a['ratio']<b['ratio']<ref for a,b in zip(points,points[1:]))
            assert max(abs(r['ratio']*r['outer']/r['inner_v']-1) for r in points)<2e-11
            last=points[-1]
            assert abs(last['p_outer']-3)<.012 and abs(last['p_inner']-3)<.035
            assert .020<1-last['ratio']/ref<.021
            ends.append(last)
        for key in ('outer','inner_v','ratio'):
            a,b,c=[r[key] for r in ends]
            assert abs(c/b-1)<2e-5 and abs(c-b)<abs(a-b)
        assert abs(ends[-1]['ratio']-ends[-2]['ratio'])<3.3e-9
    print('Rational intervals, independent RK4 and six long runs OK',errors)


def schur(t):
    # Integrate the kernel in rays centred at x. The distance singularity cancels
    # against the volume measure, without using the formula with a logarithm.
    w=1-.6*t*t
    def ray(mu):
        a=mu*t
        length=math.sqrt(1-t*t+a*a)-a
        return length*(w-.6*a*length-.2*length**2)/w
    value=math.fsum(v*ray(x) for x,v in coherent.quad(-1,1,2048))
    if t==0:
        return value,1.6
    if t==1:
        return value,1.5
    z=t*t
    formula=(t*(.9-.3*z)+(1-z)*(7-3*z)*math.log((1+t)/(1-t))/20)/(t*w)
    return value,formula


def localization():
    for i in range(101):
        direct,closed=schur(i/100)
        assert abs(direct-closed)<1e-10 and direct<=1.6000000001
    for z in map(Q,range(6)):
        D=(1-z)*(7-3*z)
        # Polynomial identity of degree at most three after clearing denominators.
        assert 2*((35-99*z)*D-2*z*(35-33*z)*(6*z-10)-5*(1-z)*(7-3*z)**2)==32*z*(7-15*z+9*z*z)
    assert 15**2<4*9*7
    assert Q(8,5)*3*Q('2.13')**2/(4*Q('3.14159')**2*Q('.41'))<Q('1.346')
    assert Q('1.346')<2*(Q(2,3)+Q(2,3)**3/3)  # lower bound on ln(5)
    samples=table('coherent')
    assert len(samples)==1000
    for i,r in enumerate(samples,1):
        n=3*2.13**2*(i/1000)/(10*math.pi**2*.41)
        assert abs(n-r['N_max'])<6e-13
        assert abs(4*n*r['energy_ratio']+math.log(.19))<1e-11
        assert abs(r['success_max']*(1-r['success_max'])-.25*math.exp(-4*n))<6e-13
        assert .5<r['success_max']<.93
        assert abs(8*math.pi*r['max_rho_planck']*r['min_Rb_planck']**2/(3*2.13)-1)<2e-11
    checks=table('coherent-check')
    diff=[abs(r['J_freq']-r['J_real']) for r in checks]
    assert len(diff)==4 and all(x>y for x,y in zip(diff,diff[1:])) and diff[-1]<2e-10
    assert max(abs(checks[-1][k]) for k in ['error_0','error_2'])<1e-11
    assert abs(coherent.real_space(256)-checks[1]['J_real'])<6e-12
    assert abs(coherent.frequencies(256,160)[1]-checks[1]['J_freq'])<6e-12
    n=4e-12*coherent.SIZE2*checks[-1]['J_real']
    assert .49999678<coherent.risk(n)<.49999679
    print('Kernel, sign identity, radii, two representations of J and coherent limit OK')


if __name__=='__main__':
    origin()
    transmission()
    localization()
