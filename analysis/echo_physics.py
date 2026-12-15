"""WISE dust-echo amplitudes, continuous thermal bounds and two-visit examples."""
from csv import DictReader, DictWriter
from functools import lru_cache
from hashlib import sha256
from heapq import heappop, heappush
from math import exp, expm1, fsum, gamma, log10, pi, sqrt
from pathlib import Path
import sys

DATA = Path(__file__).resolve().parents[1]/'data'
BASE = 'https://irsa.ipac.caltech.edu/data/WISE/docs/release/All-Sky/expsup/figures/'
RSR = {'W1':'6ade5b074dc7652e08c4de7767969126b7e48fdf4b6295bbf7f44e22d33ec1e9',
       'W2':'b0a86a7e86b07713cecfe9c853292d56f19da6c385de45f6265b676cc1330f2a'}
# Flat F_nu calibration (Jy), BCES ICCF ADC parameters and scatter.
BANDS = {'W1':(306.682,.39,2.66,.19),'W2':(170.663,.33,2.76,.18)}
MASS = {'J1028+2351':(8.29,.05),'J1053+3024':(8.76,.03)}
TILTS = (0.,.1,.2,.3,.4)
C, MPC = 299792458., 3.0856775814913673e24
HC_K = 6.62607015e-34*C/1.380649e-23*1.e6


def read(name):
    with (DATA/(name+'.csv')).open(encoding='utf-8') as fp:
        return list(DictReader(fp))


def save(suffix, rows):
    with (DATA/('echo-physics'+suffix+'.csv')).open('w',encoding='utf-8',newline='') as fp:
        out = DictWriter(fp,fieldnames=list(rows[0]),lineterminator='\n')
        out.writeheader()
        out.writerows(rows)
    print(suffix or 'bounds',len(rows))


def responses(source):
    data = []
    for band,h in RSR.items():
        file = f'RSR-{band}.txt'
        if source=='--fetch':
            from urllib.request import urlopen
            with urlopen(BASE+file, timeout=45) as f:
                body = f.read()
        else:
            body = Path(source,file).read_bytes()
        assert sha256(body).hexdigest()==h
        for line in body.decode('ascii').splitlines():
            if line and not line.startswith('#'):
                lam,qe,_ = line.split()
                data.append(dict(band=band,um=lam,qe=qe))
    save('-rsr',data)


def bandpass():
    data = read('echo-physics-rsr')
    result = {}
    for band in BANDS:
        table = [(float(r['um']),float(r['qe'])) for r in data if r['band']==band]
        # Discrete trapezoid on the 0.01 micron grid.
        weights = [y/2 if i in (0,len(table)-1) else y for i,(_,y) in enumerate(table)]
        total = fsum(weights)
        normalized = [(x,y/total) for (x,_),y in zip(table,weights)]
        result[band] = (1/fsum(y/x for x,y in normalized),normalized)
    return result


def distance(z):
    n = 512
    f = lambda x: 1/sqrt(.30966*(1+x)**3+.69034)
    scale = C/1.e3*(1+z)/67.66
    return scale*z/(3*n)*fsum((1 if j in (0,n) else 2+2*(j%2))*f(z*j/n)
                              for j in range(n+1))


def band_power(m,band,um,dl):
    # 4 pi D_L^2 nu_eff f_nu(flat), units of 10^43 erg/s.
    return 4*pi*(dl*MPC)**2*C*1.e6/um*BANDS[band][0]*1.e-66*10**(-.4*m)


def lag_rows(name,z,spec):
    for j in (1,2,3):
        logL = log10(1.26e38)+MASS[name][0]+float(spec['log'+str(j)])
        for b,(_,a,k,scatter) in BANDS.items():
            dt = 10**(k+a*(logL-45.7))*(1+z)**.38
            yield dict(name=name,band=b,epoch=j,logL=logL,lag=dt,
                       lo=dt/10**scatter,hi=dt*10**scatter)


def models(name,spec):
    m,em = MASS[name]
    for model,start,k in [('all',1,0),('recent',2,0),('recent1',2,1),('recent2',2,2)]:
        levels = [(float(spec['log'+str(i)]),float(spec['err'+str(i)]))
                  for i in range(start,4)]
        low = min(v-k*e for v,e in levels)
        high = max(v+k*e for v,e in levels)
        # One shared mass. Its upper end makes each allowed contrast largest.
        shift = log10(1.26e38)+m+k*em
        yield model,shift+low,shift+high,round(high-low,8)


@lru_cache(None)
def zeta_lower(a):
    return fsum(n**(-a) for n in range(1,65))


@lru_cache(None)
def bound(span,s):
    """Upper envelope of the two-temperature difference for 4<=a<=6, x>=0."""
    best = 0.
    heap = []
    def add(u,v,a,b):
        nonlocal best
        # The Planck ratio in the subtraction decreases with x and increases
        # with a. Positive part of full difference factors into two positives.
        contrast = 1-(1+s)*expm1(v)/expm1(v*10**(span/a))
        if contrast<=0:
            return
        # max of x^t exp(-x) on [u,v] for t=a or b. Covers all intermediate t.
        xa,xb = min(v,max(a,u)),min(v,max(b,u))
        shape = max(xa**a*exp(-xa),xb**b*exp(-xb))/(-expm1(-u))
        upper = shape*contrast/(gamma(a)*zeta_lower(b))
        if upper<=best:
            return
        x = (u+v)/2
        for t in (a,b):
            value = x**t*(1/expm1(x)-(1+s)/expm1(x*10**(span/t)))
            best = max(best,value/(gamma(t)*(zeta_lower(t)+64**(1-t)/(t-1))))
        heappush(heap,(-upper,u,v,a,b))
    add(.001,100.,4.,6.)
    while -heap[0][0]>best*1.003:
        _,u,v,a,b = heappop(heap)
        if (v-u)>.5*(b-a):
            mid = (u+v)/2
            add(u,mid,a,b)
            add(mid,v,a,b)
        else:
            mid = (a+b)/2
            add(u,v,a,mid)
            add(u,v,mid,b)
    # x < 0.001: H <= x^3/6 and the positive factor is monotone.
    small = 1e-9/6 * max(0,1-(1+s)*expm1(.001)/expm1(.001*10**(span/4)))
    # x > 100: the envelope decreases.
    large = 100**6/expm1(100)/6
    # Outward margin, independently checked in tests/check_echo_physics.py.
    return max(small,large,best,-heap[0][0])*1.0001


def endpoints(row0,row1,band,e,lam,dl):
    i = band[-1]
    if e=='raw':
        x,y = float(row0['w'+i]),float(row1['w'+i])
    else:
        x,y = float(row0['hi'+i])+float(e),float(row1['lo'+i])-float(e)
    return band_power(x,band,lam,dl),band_power(y,band,lam,dl)


def limits(name,spec,row0,row1,filters,dl):
    for model,l0,l1,span in models(name,spec):
        upper = 10**(l1-43)
        penalties = {s:upper*bound(span,s) for s in TILTS}
        for band,(lam,_) in filters.items():
            for e in ('raw','0','0.02','0.05'):
                x,y = endpoints(row0,row1,band,e,lam,dl)
                need = {s:max(0.,x-(1+s)*y)/p for s,p in penalties.items()}
                s = max(need,key=need.get)
                direct = max(0.,max(1-((1+t)*y+p)/x for t,p in penalties.items()))
                yield dict(name=name,band=band,model=model,e=e,start=row0['visit'],
                           end=row1['visit'],dl=dl,logmin=l0,logmax=l1,span=span,bright=x,
                           faint=y,s=s,limit=bound(span,s),c0=need[0],cmin=need[s],direct=direct)


def fit(name,z,spec,row0,row1,filters,dl,lags):
    # A common modified blackbody temperature is fitted to the two differences.
    _,low,high,_ = next(models(name,spec))
    L = 10**(high-43)
    f = 10**((low-high)/5)
    points = [endpoints(row0,row1,b,'raw',filters[b][0],dl) for b in BANDS]
    N = {4:pi**4/15, 5:24*1.0369277551433699}
    def spectrum(T,a=5):
        return [fsum(y*x**a/expm1(x) for x,y in
                   ((HC_K*(1+z)/um/T,w) for um,w in rsr))/N[a]
                for _,rsr in filters.values()]
    def components(T):
        hot,cold = spectrum(T),spectrum(f*T)
        return [((x-y)/L/(h-f**5*u),h) for (x,y),h,u in zip(points,hot,cold)]
    a,b = 500.,2000.
    for _ in range(46):
        mid = (a+b)/2
        (c1,h1),(c2,h2) = components(mid)
        if c1>c2:
            a = mid
        else:
            b = mid
    assert abs(c1-c2)<1.e-11
    f1,f2 = points[0][0]/L,points[1][0]/L
    g1,g2 = f1-c1*h1,f2-c1*h2
    cool = 550.
    p,q = spectrum(cool)
    r,t = spectrum(4000.,4)
    star = (p*g2-q*g1)/(p*t-q*r)
    other = (g2-star*t)/q
    assert star>0 and other>0 and 0<c1<1-other
    # Shell angle mu=cos(theta). An illustrative ratio of Planck-mean to
    # heating-mean cross sections is T/(2400 K), no inferred grain size.
    def days(T):
        cm = sqrt(L*1.e43/(16*pi*5.670374419e-5*T**4*(T/2400)))
        return cm/(C*100*86400)*(1+z)
    hot_mean = sum(r['lag'] for r in lags if r['epoch']==1)/2
    mu = 1-hot_mean/days(mid)
    assert -1+2*other<mu-c1<mu+c1<1
    return dict(name=name,start=row0['visit'],end=row1['visit'],T_hot=mid,T_low=f*mid,
                cover=c1,background1=g1/f1,background2=g2/f2,T_cool=cool,
                cover_cool=other,star=star,mu=mu,hot_lo=days(mid)*(1-mu-c1),
                hot_hi=days(mid)*(1-mu+c1),cool_lo=days(cool)*(2-2*other),cool_hi=days(cool)*2)


def main():
    if len(sys.argv)==2:
        responses(sys.argv[1])
    filters = bandpass()
    observations = {(r['name'],r['visit']):r for r in read('infrared')}
    compare = {r['name']:r for r in read('infrared-change') if r['band']=='W1'}
    specs = {r['name']:r for r in read('reactivation-spectra')}
    rows,delays,examples = [],[],[]
    for name in MASS:
        spec = specs[name]
        z = float(spec['z'])
        dl = distance(z)
        start,end = (observations[name,compare[name][j]] for j in ('start','end'))
        delays.extend(lag_rows(name,z,spec))
        rows.extend(limits(name,spec,start,end,filters,dl))
        examples.append(fit(name,z,spec,start,end,filters,dl,[x for x in delays if x['name']==name]))
    save('-lag',delays)
    save('',rows)
    save('-fit',examples)
    save('-bounds',[dict(span=d,s=s,limit=bound(d,s))
                    for d in sorted({r['span'] for r in rows}) for s in TILTS])


if __name__=='__main__':
    main()
