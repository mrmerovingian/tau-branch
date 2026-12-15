"""Certify the domain, including the fastest acoustic part and gauge margin."""
from csv import DictReader
from fractions import Fraction as F
from math import cos, sin
from pathlib import Path
import sys

from check_parent_bounds import sin as sin_bounds, cos as cos_bounds, tan

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'analysis'))
from quantum import Box, S, ONE, root
from shear_bounds import propagate


U,ELL = F(1,1000),F(1,512)
XI = F('1.18')-3*ELL/32
START,END,N = 30889,30895,128000


def constraints():
    # The unchanged reference bounds on r_i, theta_i are from check_parent_bounds.
    rbmax = 1/F('.86')
    eb = (sin_bounds(F('1.2'))[1]/cos_bounds(F('.222'))[0])**2
    assert eb+U**2*rbmax**2/6 < F('.9141')
    assert 1+F('1.02')**2*(tan(F('.222'))[1]**2+U**2*rbmax**2/6)<2
    assert 2*F('.0001')/(F('.01')*F('.93'))<F('.022')
    assert F('.022')**2<F('.001')*F('.86')**2
    limit = F('.9141')*F('1.02')**2*(1+F('.001')/3)
    assert limit<F('.953')
    assert rbmax*F('1.02')*limit+U**2*19/6 < F('1.14')
    assert F('1.20')*rbmax**3 < F('.75')*F('2.25')**2/2


def cbox(x):
    """Monotone factor of the smoothed upper speed at x=N/D."""
    t = Box(x-S,x-S)
    return root(1+(t+root(t.sq()+ONE/10**6))/2)


def contains(b,v):
    # Floats only compare the plotted numbers with the proof intervals.
    assert b.lo/S-2e-10<=v<=b.hi/S+2e-10,(v,b.pretty())


def compare(row,intervals,fields):
    for key,value in zip(fields,intervals):
        contains(value,row[key])
    x = row['xi']
    assert abs(row['left']+row['right']-1.47)<1e-12
    assert row['left']<x<row['right']
    for name,direction in [('minus',-1),('plus',1)]:
        assert abs(row[name]-row['H']*row['R']-direction*cos(x))<1e-12


def main():
    if not __debug__:
        raise RuntimeError('The certificate requires assertions')
    constraints()
    with (ROOT/'data'/'pulse-domain.csv').open() as stream:
        rows={F(row['eta']):{k:float(v) for k,v in row.items()} for row in DictReader(stream)}
    grid = ({F(i,1000) for i in range(-200,231)}
            |{F(i,8000) for i in range(1841,1913)}
            |{F(i,N) for i in range(30593,30913)})
    assert set(rows)==grid and len(rows)==823
    light_path=guard_path=chi=tau=0*ONE
    first_unknown=first_negative=None
    start_x = 118*ONE/100-3*ONE/(32*512)
    count=0
    lower_speed=10*S
    high_speed=0
    for i,n,(h,d,a,a3),cell in propagate(16000,3864,4,8,0,1000):
        r,B,z,m,u,s,f,k=cell
        assert r.lo>0 and k.lo>0 and z.lo>-S and u.lo>0
        assert d.lo>483*S//100000
        # Isotropy is exact by uniqueness, so both spatial bounds are valid.
        assert s.lo<=0<=s.hi and f.lo<=0<=f.hi
        a=Box(max(a.lo,a3.lo),min(a.hi,a3.hi))
        if a.lo<=0 and first_unknown is None:
            first_unknown=F(i,n)
        if a.hi<0 and first_negative is None:
            first_negative=F(i+1,n)
        if i*100<=-n:
            assert h.hi<0
        elif i*100>=n:
            assert h.lo>0
        else:
            potential = 3*(B.sq()+r.sq())-r.sq().sq()*r.sq()/100
            rate = potential/3-h.sq()-((1+z).sq()*r.sq().sq()*r.sq()/50+u.sq())/3
            assert rate.lo>9*S//10
        cs2 = a/d
        lower_speed=min(lower_speed,cs2.lo)
        high_speed=max(high_speed,cs2.hi)
        if i*1000==-55*n:
            assert cs2.lo>11*S//10
        lapse=ONE/(r*(1+z))
        hrad=root(k)
        light=hrad*lapse
        assert light.lo>9998*S//10000 and light.hi<10002*S//10000
        guard=light*Box(cbox(cs2.lo).lo,cbox(cs2.hi).hi)+3*ONE/1000
        def sample(label):
            row=rows.pop(label,None)
            if row is None:
                return
            left=28*ONE/100+guard_path
            right=119*ONE/100-guard_path
            xi=start_x-light_path
            compare(row,(xi,left,right,light,guard,cs2,h,d,a,chi,tau),
                    'xi left right light guard cs2 H D N chi tau'.split())
            assert sin(xi.lo/S)/(hrad.hi/S)-1e-10<=row['R']<=sin(xi.hi/S)/(hrad.lo/S)+1e-10
        sample(F(i,n))
        if i*10==-n:
            # The entire range of incoming labels lies above 1.077 at this time.
            assert F('1.18')-ELL-F(light_path.hi,S)>F('1.077')
            assert h.hi<-113*S//100 and hrad.hi<95*S//100
            assert F('1.13')*sin_bounds(F('1.077'))[0]>F('.95')*cos_bounds(F('1.077'))[1]
        if n==N and START<=i<END:
            # Bound the full cells, not just the plotted endpoints.
            xi0=XI-F((light_path+light/n).hi,S)
            xi1=XI-F(light_path.lo,S)
            assert F('.73842')<xi0<=xi1<F('.73852')
            assert F('.690')<sin_bounds(xi0)[0]*S/hrad.hi
            assert sin_bounds(xi1)[1]*S/hrad.lo<F('.696')
            assert 0<h.lo<h.hi<61*S//100
            assert F('.61')*F('.696')<cos_bounds(xi1)[0]
            assert chi.lo>578*S//10**6 and (chi+lapse*u/n).hi<580*S//10**6
            assert tau.lo>455*S//1000 and (tau+lapse/n).hi<456*S//1000
        light_path+=light/n
        guard_path+=guard/n
        tau+=lapse/n
        chi+=lapse*u/n
        count+=1
        if i==30911 and n==N:
            sample(F(i+1,n))
    assert count==8352 and not rows
    assert first_unknown==F(START,N) and first_negative==F(END,N)
    assert high_speed<1276*S//1000 and lower_speed<0
    assert 44149*S//100000 < light_path.lo<=light_path.hi < 44152*S//100000
    assert guard_path.hi<446*S//1000 and guard_path.hi-light_path.lo<44*S//10000
    assert F('1.18')-ELL-F('.44152')-F('.446')>F('.29')
    assert F('1.18')+2*ELL+F('.0044')<F('1.189')
    print('certified',count,'cells,',len(grid),'table rows')
    print('light',light_path.pretty(),'guard',guard_path.pretty())
    print('first loss',first_unknown,first_negative,'maximum speed squared below 1.276')


if __name__=='__main__':
    main()
