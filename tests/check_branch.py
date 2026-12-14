"""Independent geodesics in proper time and direct tensor/constraint checks."""
import csv
import sys
from math import sqrt, hypot, pi
from pathlib import Path

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'analysis'))
from branch import K,LAM,C,STATION,R0,EPS,interior,time,profile,flight,window,distance,horizons,potential


def rows(name):
    with (ROOT/'data'/(name+'.csv')).open() as f:
        return [{k:float(v) if k!='quantity' else v for k,v in r.items()} for r in csv.DictReader(f)]


def integrate(row,b,n):
    # No use of the optical distance formula or comoving momentum integral.
    a=1.
    p=row['E']
    f=potential(row['entry'])
    w=(p*p-1)/(sqrt(p*p-f)+p*sqrt(1-f))
    start=row['t_entry']
    dt=(row['t_hit']-start)/n
    def rhs(t,u,v):
        z=interior(u,t,b)
        return -v/hypot(1,v)/z['L'],-(z['H']+z['shear'])*v
    for i in range(n):
        t=start+dt*i
        ka,kw=rhs(t,a,w)
        la,lw=rhs(t+dt/2,a+ka*dt/2,w+kw*dt/2)
        ma,mw=rhs(t+dt/2,a+la*dt/2,w+lw*dt/2)
        na,nw=rhs(t+dt,a+ma*dt,w+mw*dt)
        a+=dt*(ka+2*la+2*ma+na)/6
        w+=dt*(kw+2*lw+2*mw+nw)/6
    return a


def check_field():
    def deriv(func,x,h):
        return (func(x-2*h)-8*func(x-h)+8*func(x+h)-func(x+2*h))/(12*h)
    for b in (-1,1):
        for t in (-4,-1.35,-.01,0,.28,1.7,3.8,12):
            for a in (.032,.041,.05,.057,.062,.071,.15,1.):
                z=interior(a,t,b)
                assert z['grad_ratio']>.985 and z['rho']>=0
                # Misner-Sharp constraints, pressure and shear from geometry.
                def mass(x):
                    s=interior(x,t,b)
                    return s['radius']**3*s['H']**2
                da=lambda key:deriv(lambda x:interior(x,t,b)[key],a,.000003)
                dt=lambda key:deriv(lambda x:interior(a,x,b)[key],t,.0001)
                assert abs(z['L']-da('radius'))<2e-8
                assert abs(deriv(mass,a,.000003)/(z['radius']**2*z['L'])-z['rho'])<3e-8
                assert abs(z['H']+z['shear']-dt('L')/z['L'])<3e-9
                assert abs(2*dt('H')+3*z['H']**2+z['p'])<3e-9
                assert abs(z['pt']-z['p']-z['radius']*da('p')/(2*z['L']))<1e-8
                assert abs(dt('rho')+(z['H']+z['shear'])*(z['rho']+z['p'])+
                           2*z['H']*(z['rho']+z['pt']))<1e-8
                assert abs(dt('shear')+z['shear']*(2*z['H']+z['shear'])-z['tide'])<1e-8
                if a==1:
                    assert abs(1-z['radius']**2*z['H']**2-potential(z['radius']))<1e-10
    for b in (-1,1):
        for i in range(201):
            r=interior(R0,time(4.6+.001*i),b)
            assert r['shear']*b>7.6e-5 and r['tide']*b<0
    assert profile(.005,-1)==profile(.005,1)==(K,0.)


def check():
    check_field()
    tab={r['quantity']:(r['lower'],r['upper']) for r in rows('branch-bounds')}
    assert len(tab)==20
    r=window()
    assert r['begin']<r['eta_begin']<r['eta_finish']<r['finish']
    p=rows('flight')
    for b,x in enumerate(p):
        assert abs(integrate(x,0,1200))<1e-10
        assert abs(integrate(x,1,12000))<1e-6
        assert abs(integrate(x,-1,12000))<1e-6
        assert 0<x['v_send'] and r['r_plus']<x['entry']<STATION<r['r_c']
        assert r['start']<x['eta_hit']<r['end']
        assert abs(flight(x['entry'])['eta_hit']-x['eta_hit'])<1e-9
    assert p[0]['t_hit']<3.73-.17<3.73+.17<p[1]['t_hit']
    assert p[1]['E']==p[0]['E'] and p[1]['v_send']>p[0]['v_send']
    assert pi/(2*tab['box_delay'][1])>353
    for k in [1.8077,K,1.8079]:
        for l in [.05316,LAM,.05318]:
            h,o,c=horizons(k,l)
            light=lambda a:distance(a,None,k,l,1024)
            assert h<o<2.15<STATION<c
            for key,y in [('eta_h',light(h)),('future',light(None)),
                          ('shell',light(4.6)),('shell',light(4.8))]:
                lo,hi=tab['box_'+key]
                assert lo<y<hi
    assert tab['box_future'][1]-.985*.95<tab['box_shell'][0]
    assert tab['box_eta_h'][0]+.985*.95>tab['box_shell'][1]
    assert tab['box_arrival_0'][1]<1.715-.028<1.715+.028<tab['box_arrival_1'][0]
    assert all(r['eta_hit']>s['eta_hit'] for r,s in zip(rows('flight-scan'),rows('flight-scan')[1:]))
    print('OK — gradients, conservation, exterior match, timelike motion, intervals, causal margins')


if __name__=='__main__':
    check()
