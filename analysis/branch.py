"""Two independent examples in a collapsing and expanding de Sitter dust patch.
All times and radii are in bounce units. No libraries beyond Python 3.10+.
"""
from math import sqrt, asinh, sinh, cosh, pi, fsum, hypot
from functools import lru_cache
from autonomy import integral, root
from transit import save

K,LAM=1.8078,.05317
C=K+LAM
R0=.05
EPS=.01
LOWER=.985
STATION=2.20
ENERGY=1.34
ENTRIES=(2.17,2.15)


def potential(a,k=K,l=LAM):
    return 1-l*a*a-k/a+(k+l)/a**4


def horizons(k=K,l=LAM):
    d=sqrt(k*k-32*l*(k+l))
    x=(8*(k+l)/(k+d))**(1/3)
    y=((k+d)/(4*l))**(1/3)
    f=lambda r:potential(r,k,l)
    if not (f(x)<0<f(y)):
        raise ValueError("Three simple roots required")
    return root(f,1,x),root(f,x,y),root(f,y,2/sqrt(l))


def time(a,k=K,l=LAM):
    return 2*asinh(sqrt(l*(a**3-1)/(k+2*l)))/(3*sqrt(l))


def bg(t):
    return (1+(K+2*LAM)*sinh(1.5*sqrt(LAM)*t)**2/LAM)**(1/3)


@lru_cache(maxsize=8192)
def distance(a,p=None,k=K,l=LAM,n=512):
    # u^2=1-1/A. Light travel distance or comoving distance of a timelike probe.
    def fn(u):
        y=1-u*u
        weight=1 if p is None else p*y/hypot(1,p*y)
        return 2*weight/sqrt((1+y+y*y)*(l+(k+l)*y**3))
    return integral(fn,sqrt(1-1/a) if a is not None else 1,n)


def profile(a,b):
    z=(a-R0)/(.5*R0)
    if abs(z)>=1:return K,0.
    return K*(1+b*EPS*z*(1-z*z)**4),2*K*b*EPS*(1-z*z)**3*(1-9*z*z)/R0


def interior(a,t,b):
    k,dk=profile(a,b)
    d=hypot(k,2*sqrt(LAM*C))
    x=2*C/(d+k)+d*sinh(1.5*sqrt(LAM)*t)**2/LAM
    A=x**(1/3)
    H=d*sinh(3*sqrt(LAM)*t)/(2*x*sqrt(LAM))
    u=(k-2*C/x)/(d*d)
    z=a*dk
    den=1+z*u/3
    h_k=2*C*H/(x*d*d)
    diff=z*h_k/den
    acc= LAM-k/(2*x)+2*C/(x*x)
    tide=z*((k-8*C/x)*u-1)/(2*x*den)
    rho=3*H*H+2*H*diff
    pressure=-3*(LAM+C/(x*x))
    angular=pressure+3*C*z*u/(x*x*den)
    return dict(A=A,radius=a*A,L=A*den,H=H,shear=diff,tide=tide,acc=acc,
                rho=rho,p=pressure,pt=angular,grad_ratio=A*den/bg(t))


def station_time(entry,e=ENERGY):
    # v at the static station relative to the surface passing that radius.
    def slope(a,w):
        q=sqrt(w*w-potential(a))
        return 1/(q*(q+w))
    return integral(lambda r:slope(r+entry,1)-slope(r+entry,e),STATION-entry,128)


def flight(entry,e=ENERGY):
    v=sqrt(1-potential(entry))
    p=entry*(e*e-1)/(e*v+sqrt(e*e-potential(entry)))
    reach=distance(entry,p)
    if reach>=1 or reach+distance(None,p)<=1:raise ValueError("No post-bounce arrival")
    hit=root(lambda a:distance(a,p)+reach-1,1,200)
    return dict(entry=entry,E=e,p=p,v_send=station_time(entry,e),
                tau_send=sqrt(potential(STATION))*station_time(entry,e),
                t_entry=-time(entry),eta_entry=-distance(entry),a_bounce=1-reach,
                A_hit=hit,t_hit=time(hit),eta_hit=distance(hit))


def window():
    h,o,c=horizons()
    future=distance(None)
    eta_h=distance(h)
    return dict(kappa=K,lam=LAM,r_minus=h,r_plus=o,r_c=c,eta_minus=eta_h,
                eta_plus=distance(o),eta_c=distance(c),eta_infty=future,
                start=future-1,end=eta_h+1,begin=future-LOWER*(1-R0),
                finish=eta_h+LOWER*(1-R0),t_begin=time(4.6),t_finish=time(4.8),
                eta_begin=distance(4.6),eta_finish=distance(4.8))


def main():
    w=window()
    flights=[dict(bit=b,**flight(a)) for b,a in enumerate(ENTRIES)]
    dv=flights[1]['v_send']-flights[0]['v_send']
    w.update(delta_v=dv,delta_tau=dv*sqrt(potential(STATION)),min_energy=pi/(2*dv),
             min_scale=sqrt(pi/(dv*K)))
    print(w)
    print(*flights,sep='\n')
    save('branch.csv',[w])
    save('flight.csv',flights)
    pts=[]
    for row in flights:
        for j in range(241):
            t=row['t_entry']+(row['t_hit']-row['t_entry'])*j/240
            a=bg(t)
            sign=-1 if t<0 else 1
            x=row['a_bounce']-sign*distance(a,row['p'])
            pts.append(dict(bit=row['bit'],t=t,eta=sign*distance(a),a=max(0,x),r=a*max(0,x)))
    save('flight-path.csv',pts)
    results=[]
    for b in (-1,1):
        for j in range(401):
            a=1+j/100
            t=time(a)
            results.append(dict(sign=b,t=t,eta=distance(a),**interior(R0,t,b)))
    save('shell.csv',results)
    print('read interval',[(a,interior(R0,time(a),1)['shear'],interior(R0,time(a),-1)['shear'])
                           for a in (4.6,4.8)])
    profiles=[]
    for b in (-1,1):
        for j in range(201):
            a=j/2000
            k,dk=profile(a,b)
            profiles.append(dict(sign=b,a=a,k=k,dk=dk,**interior(a,time(4.7),b)))
    save('shell-profile.csv',profiles)
    changes=[]
    for j in range(201):
        a=2.1+.1*j/200
        r=flight(a)
        changes.append(dict(**r,before=int(r['eta_hit']<w['end']),isolated=int(r['eta_hit']>w['start'])))
    save('flight-scan.csv',changes)


if __name__=='__main__':
    main()
