"""Two-temperature response to one variable source, in the actual WISE passbands."""
from csv import DictReader, DictWriter
from functools import lru_cache
from math import expm1, fsum, pi, sqrt
from pathlib import Path
from statistics import median

DATA = Path(__file__).resolve().parents[1]/'data'
C = 29979245800.             # cm s^-1
SIGMA = 5.670374419e-5       # cgs
HC_K = 6.62607015e-27*C/1.380649e-16*1.e4
PC = 3.0856775814913673e18
LIMIT = 1800
ETA = (1.,.3,.1)            # ratio of cooling/heating efficiencies at 1500 K
NORM = (pi**4/15,24.886266123440878,120*pi**6/945)
SCENARIOS = {'nominal':(1.,0.),'near':(3.,.5),'wide':(5.,.75)}
BANDS = ('W1','W2')


def records(key):
    with (DATA/(key+'.csv')).open(encoding='utf-8') as f:
        return list(DictReader(f))


def save(suffix,rows):
    with (DATA/('dust-radii'+suffix+'.csv')).open('w',encoding='utf-8',newline='') as f:
        header = max((list(r.keys()) for r in rows),key=len)
        out = DictWriter(f,fieldnames=header,lineterminator='\n')
        out.writeheader()
        out.writerows(rows)
    print(suffix or 'thresholds',len(rows))


def distance(z):
    n=1024
    value=fsum((1 if j in (0,n) else 2+2*(j%2))/sqrt(.30966*(1+z*j/n)**3+.69034)
               for j in range(n+1))
    return (1+z)*C/1.e5/67.66*z/(3*n)*value*PC*1.e6


@lru_cache(None)
def filters():
    rows=records('echo-physics-rsr')
    grids=[]
    for b in BANDS:
        data=[(float(r['um']),float(r['qe'])) for r in rows if r['band']==b]
        w=[(l,y/2 if i in (0,len(data)-1) else y) for i,(l,y) in enumerate(data)]
        factor=fsum(y for _,y in w)
        grids.append([(l,y/factor) for l,y in w])
    return grids


def powers(z,L,flux):
    return tuple(4*pi*distance(z)**2*C*1.e4*fsum(w/l for l,w in r)*m*1.e-26/L
                 for r,m in zip(filters(),flux))


@lru_cache(None)
def heat(z,T,beta):
    # Each output is (mean nu L_nu, derivative w.r.t. ln L) per unit intercepted L.
    bands=[]
    a=4+beta
    for grid in filters():
        mean=resp=0.
        for um,w in grid:
            x=HC_K*(1+z)/um/T
            p=w*x**a/expm1(x)/NORM[beta]
            mean+=p
            resp+=p*x/(-expm1(-x))/a
        bands.extend((mean,resp))
    return bands


def colour(z,T,beta):
    _,d1,_,d2=heat(z,T,beta)
    return d2/d1


def radius(L,T,beta):
    # Radius in light-days in the local rest frame.
    eta = ETA[beta]*(T/1500)**beta
    return sqrt(L/(16*pi*SIGMA*T**4*eta))/(C*86400)


def ceiling(z,L,t1,t2,mixed=False,geometry=False):
    # Largest lower temperature cut not ruled out by the moment inequality.
    hot=colour(z,LIMIT,2 if mixed else 1)
    def allowed(T):
        k=colour(z,T,0 if mixed else 1)/hot
        B=2*(1+z)*radius(L,T,1)
        return (B>t2 and k*t1*(B-t2)>t2*(B-t1)) if geometry else k*t1>t2
    low,high=400.,float(LIMIT)
    assert allowed(low)
    if not allowed(high):
        while high-low>1.e-5:
            m=(high+low)/2
            if allowed(m):
                low=m
            else:
                high=m
    return high


def kernel(z,L,t1,t2):
    """Moment-only example. Set d_c just above its critical threshold."""
    h,c=LIMIT,500
    _,h1,_,h2=heat(z,h,1)
    _,c1,_,c2=heat(z,c,1)
    rh,rc = (radius(L,t,1)*(1+z) for t in (h,c))
    k=c2*h1/(c1*h2)
    lim=t1*t2*(k-1)/(k*t1-t2)
    assert lim<2*rc
    for j in range(1,60):
        dc=lim+(2*rc-lim)*2**(-j)
        dh=(k*t1*(dc-t2)-t2*(dc-t1))/(k*(dc-t2)-(dc-t1))
        if not 0<dh<min(t1,2*rh):
            continue
        muh,muc=1-dh/rh,1-dc/rc
        if abs(muh-muc)<1.e-6:
            continue
        ratio=(t1-dh)/(dc-t1)*h1/c1
        ch=.5*min(1-abs(muh),(1-abs(muc))/ratio,abs(muh-muc)/(1+ratio))
        cc=ratio*ch
        return dict(th=h,tc=c,beta=1,ch=ch,cc=cc,muh=muh,muc=muc,dh=dh,dc=dc,
                    rh=rh/(1+z),rc=rc/(1+z),w1=ratio*c1/(h1+ratio*c1),w2=ratio*c2/(h2+ratio*c2))
    raise AssertionError('No explicit moment solution')


def fit(z,L,x,t1,t2,factor,background,beta,high):
    """At each temperature pair solve the two flux and two response equations."""
    f1,f2=[p*(1-background)/factor for p in x]
    grid=range(400,high+1,25)
    thermal={T:heat(z,T,beta) for T in grid}
    times={T:(1+z)*radius(L*factor,T,beta) for T in grid}
    count=0
    best=None
    for th in range(1000,high+1,25):
        h1,a1,h2,a2=thermal[th]
        for tc in range(400,th,25):
            c1,b1,c2,b2=thermal[tc]
            det=h1*c2-h2*c1
            ch=(c2*f1-c1*f2)/det
            cc=(h1*f2-h2*f1)/det
            if min(ch,cc)<=0 or ch+cc>1:
                continue
            w1=cc*b1/(ch*a1+cc*b1)
            w2=cc*b2/(ch*a2+cc*b2)
            assert w2>w1
            dh=t1-w1*(t2-t1)/(w2-w1)
            dc=t1+(1-w1)*(t2-t1)/(w2-w1)
            uh,uc=times[th],times[tc]
            muh,muc=1-dh/uh,1-dc/uc
            margin=min(1-abs(muh)-ch,1-abs(muc)-cc,(abs(muh-muc)-ch-cc)/2)
            if margin<=.05:
                continue
            count+=1
            extent=max(dh+ch*uh,dc+cc*uc)
            if best is None or extent<best[0]:
                best=extent,dict(beta=beta,th=th,tc=tc,rh=uh/(1+z),rc=uc/(1+z),
                                 ch=ch,cc=cc,muh=muh,muc=muc,dh=dh,dc=dc,
                                 hlo=dh-ch*uh,hhi=dh+ch*uh,clo=dc-cc*uc,chi=dc+cc*uc,
                                 w1=w1,w2=w2)
    return count,best


def main():
    sample={r['id']:r for r in records('echo-sample')}
    selection=sorted((r for r in records('echo-contrast') if int(r['gap'])>0),
                     key=lambda x:-int(x['gap']))
    assert len(selection)==6
    lags={(r['id'],r['band']):r for r in records('echo-sample-lag')}
    data=records('echo-six-flux')
    constraints,examples,scan,timing,energy=[],[],[],[],[]
    for r in selection:
        ident=r['id']
        flux=[median(float(p['adc']) for p in data if p['id']==ident and p['band']==b)
              for b in BANDS]
        z=float(sample[ident]['z'])
        logL=float(sample[ident]['logL'])
        L=10**logL
        x=powers(z,L,flux)
        for b,band in enumerate(BANDS):
            records_b = [p for p in data if p['id']==ident and p['band']==band]
            for k in (0,1,2):
                reduced = [float(p['adc'])-k*float(p['adc_err']) for p in records_b]
                high = logL+k*float(sample[ident]['errL'])
                unit = x[b]/flux[b]*10**(logL-high)
                energy.append(dict(id=ident,band=band,k=k,n=len(reduced),logmax=high,
                                   minflux=min(reduced),medianflux=median(reduced),
                                   xmin=min(reduced)*unit,xmedian=median(reduced)*unit,
                                   other=max(0.,1-1/(median(reduced)*unit))))
        for mode in ('adc','jav','gap'):
            if mode=='gap':
                t1,t2=int(r['upper1']),int(r['lower2'])
            else:
                t1,t2=[int(lags[ident,b][mode]) for b in BANDS]
            constraints.append(dict(id=ident,mode=mode,t1=t1,t2=t2,ratio=t2/t1,z=z,logL=logL,
                                    m1=flux[0],m2=flux[1],x1=x[0],x2=x[1],
                                    tmix=ceiling(z,L,t1,t2,mixed=True),
                                    tfix=ceiling(z,L,t1,t2),tgeo=ceiling(z,L,t1,t2,geometry=True)))
            timing.append(dict(id=ident,mode=mode,**kernel(z,L,t1,t2)))
            for scenario,(f,g) in SCENARIOS.items():
                candidates=[]
                for beta in range(3):
                    for high in (1500,LIMIT):
                        n,best=fit(z,L,x,t1,t2,f,g,beta,high)
                        scan.append(dict(id=ident,mode=mode,scenario=scenario,factor=f,background=g,
                                         beta=beta,eta=ETA[beta],tmax=high,n=n,extent=best[0] if best else ''))
                        if high==LIMIT and best:
                            candidates.append(best)
                winner=min(candidates,key=lambda x:x[0])[1] if candidates else {}
                examples.append(dict(id=ident,mode=mode,scenario=scenario,found=int(bool(winner)),**winner))
    save('',constraints)
    save('-fit',examples)
    save('-grid',scan)
    save('-timing',timing)
    save('-energy',energy)


if __name__=='__main__':
    main()
