"""Independent checks of finite WISE filters, continuous temperature bounds and belts."""
import csv
from functools import lru_cache
from math import exp, fsum, isclose, log, pi, sqrt, tanh
from pathlib import Path
from statistics import median

DATA = Path(__file__).resolve().parents[1]/'data'
C = 299792458
K = 1.380649e-23
H = 6.62607015e-34
SIGMA = 2*pi**5*K**4/(15*C*C*H**3)
CASES = {'nominal':(1.,0.),'near':(3.,.5),'wide':(5.,.75)}
BANDS = ('W1','W2')


def load(name):
    with (DATA/(name+'.csv')).open(encoding='utf-8') as f:
        return list(csv.DictReader(f))


def close(a,b,tol=2e-8):
    assert isclose(float(a),float(b),rel_tol=tol,abs_tol=1e-11),(a,b)


def passband(b):
    raw = [(float(r['um']),float(r['qe'])) for r in load('echo-physics-rsr') if r['band']==b]
    assert all(x==(j+253)/100 for j,(x,_) in enumerate(raw))
    band = [(C*1.e6/um,v*(1 if j in (0,len(raw)-1) else 2)) for j,(um,v) in enumerate(raw)]
    s = fsum(v for _,v in band)
    return [(nu,v/s) for nu,v in band]


GRID = [passband(b) for b in BANDS]


def monotone(z):
    # Worst-case differences of the two means for every T in a 25 K cell,
    # 4<=alpha<=6. See notes/dust-radii.md.
    for lo in range(400,1800,25):
        values = []
        for j,(t,u,a) in enumerate(((lo,lo+25,4),(lo+25,lo,6))):
            m = g = l = 0.
            for nu,w in GRID[j]:
                x = H*(1+z)*nu/(K*t)
                v = w*x**(a+1)*exp(-x)/(1-exp(-x))**2
                y = x*t/u
                m += v
                g += v*y/tanh(y/2)
                l += v*log(nu)
            values.append((g/m,l/m))
        assert values[0][0]-values[1][0]>.66
        assert values[0][1]-values[1][1]>.28


@lru_cache(None)
def signal(z,T,b):
    # Direct Planck spectrum, SI frequencies. The analytic response is
    # checked separately against a numerical derivative.
    a = b+4
    n = (6.493939402266829,24.886266123440878,122.0811674381339)[b]
    out = []
    for grid in GRID:
        f = d = 0.
        for nu,w in grid:
            x = H*nu*(1+z)/(K*T)
            v = w*x**a/n/(exp(x)-1)
            f += v
            d += v*x*(1+1/(exp(x)-1))/a
        out.extend((f,d))
    return out


def lagday(T,b,L):
    eta = (1,.3,.1)[b]*(T/1500)**b
    return sqrt((L*1e-7)/(4*4*pi*SIGMA*eta))/T**2/(C*86400)


def test_bound(row):
    z = float(row['z'])
    L = 10**float(row['logL'])
    t1,t2 = int(row['t1']),int(row['t2'])
    close(row['ratio'],t2/t1)
    def passes(temp,key):
        _,a,_,b = signal(z,1800,int(key=='tmix')+1)
        _,x,_,y = signal(z,temp,0 if key=='tmix' else 1)
        contrast = y*a/(b*x)
        if key!='tgeo':
            return contrast>t2/t1
        # Largest shift possible at fixed t1 with weights only at 0 and B.
        end = 2*(1+z)*lagday(temp,1,L)
        if end<=t1:
            return False
        u = t1/end
        return end*contrast*u/(1-u+contrast*u)>t2
    for key in ('tmix','tfix','tgeo'):
        t = float(row[key])
        assert 400<t<=1800 and passes(t-.00005,key)
        assert t==1800 or not passes(t+.00005,key)
    assert float(row['tmix'])>=float(row['tfix'])>=float(row['tgeo'])


def witness(ex,source,lum,host,times=False):
    z = float(source['z'])
    L = 10**float(source['logL'])*lum
    b = int(ex['beta'])
    ranges = []
    parts = []
    for tag in ('h','c'):
        t,r,f,u = (float(ex[k+tag]) for k in ('t','r','c','mu'))
        assert f>0 and -1<u-f<u+f<1
        ranges.append((u-f,u+f))
        close(r,lagday(t,b,L))
        # Integrate over the solid-angle interval.
        limits = ((1-u-f)*(1+z)*r,(1-u+f)*(1+z)*r)
        d = sum(limits)/2
        close(d,ex['d'+tag])
        if not times:
            for k,v in zip(('lo','hi'),limits):
                close(v,ex[tag+k])
        parts.append((f,d,signal(z,t,b)))
    assert min(ranges[0][1],ranges[1][1])<max(ranges[0][0],ranges[1][0])
    for j in (1,2):
        weights = [f*s[2*j-1] for f,d,s in parts]
        close(weights[1]/sum(weights),ex['w'+str(j)])
        close(sum(f*d*s[2*j-1] for f,d,s in parts)/sum(weights),source['t'+str(j)])
        if not times:
            close(lum*sum(f*s[2*j-2] for f,d,s in parts)/(1-host),source['x'+str(j)])


def audit_grid(entry,source):
    # Invert by the response-weighted first moments, not by response fractions.
    lum,host = CASES[entry['scenario']]
    b,high = int(entry['beta']),int(entry['tmax'])
    z = float(source['z'])
    L = 10**float(source['logL'])*lum
    t1,t2 = int(source['t1']),int(source['t2'])
    x,y = [float(source['x'+str(j)])*(1-host)/lum for j in (1,2)]
    extent = []
    for cold in range(400,high,25):
        c,u,d,v = signal(z,cold,b)
        rc = lagday(cold,b,L)*(1+z)
        for hot in range(max(1000,cold+25),high+1,25):
            a,m,e,n = signal(z,hot,b)
            rh = lagday(hot,b,L)*(1+z)
            left = (x-y*c/d)/(a-e*c/d)
            right = (y-e*left)/d
            if min(left,right)<=0:
                continue
            p = t1*(m*left+u*right)
            q = t2*(n*left+v*right)
            dh = (p*v-q*u)/((m*v-u*n)*left)
            dc = (q*m-p*n)/((m*v-u*n)*right)
            band1 = dh/rh-left-.05,dh/rh+left+.05
            band2 = dc/rc-right-.05,dc/rc+right+.05
            if not 0<min(band1+band2)<max(band1+band2)<2:
                continue
            if band1[1]>=band2[0] and band2[1]>=band1[0]:
                continue
            extent.append(max(dh+left*rh,dc+right*rc))
    assert len(extent)==int(entry['n'])
    if extent:
        close(min(extent),entry['extent'])


def main():
    assert 3.9/(1-exp(-3.9))<4
    assert sqrt(3/pi)/(1-exp(-3.9))<.998
    flux = load('echo-six-flux')
    obj = {r['id']:r for r in load('echo-sample')}
    lags = {(r['id'],r['band']):r for r in load('echo-sample-lag')}
    sources = {(r['id'],r['mode']):r for r in load('dust-radii')}
    assert len(sources)==18
    for ident in set(k[0] for k in sources):
        z = float(obj[ident]['z'])
        monotone(z)
        n = 4096
        dist = fsum(1/sqrt(.30966*(1+z*(j+.5)/n)**3+.69034) for j in range(n))
        dist *= z/n*(1+z)*C/67660*3.0856775814913673e22
        for i,b in enumerate(BANDS,1):
            values = [(float(r['adc']),float(r['adc_err'])) for r in flux if r['id']==ident and r['band']==b]
            m = median(v for v,e in values)
            nu = fsum(w*x for x,w in GRID[i-1])
            factor = nu*4*pi*dist**2*1e-22
            for mode in ('adc','jav','gap'):
                row = sources[ident,mode]
                assert row['logL']==obj[ident]['logL'] and row['z']==obj[ident]['z']
                close(row['m'+str(i)],m)
                close(row['x'+str(i)],m*factor/10**float(row['logL']))
                t = lags[ident,b]
                choice = (max(int(t[k])+int(t[k+'_plus']) for k in ('raw','adc','jav')) if i==1
                          else min(int(t[k])-int(t[k+'_minus']) for k in ('raw','adc','jav')))
                assert int(row['t'+str(i)])==(choice if mode=='gap' else int(t[mode]))
            energy = [r for r in load('dust-radii-energy') if r['id']==ident and r['band']==b]
            assert len(energy)==3
            for row in energy:
                k = int(row['k'])
                upper = float(obj[ident]['logL'])+k*float(obj[ident]['errL'])
                close(row['logmax'],upper)
                y = [v-k*e for v,e in values]
                close(row['xmin'],min(y)*factor/10**upper)
                close(row['xmedian'],median(y)*factor/10**upper)
                close(row['other'],max(0,1-10**upper/(factor*median(y))))
                if ident=='1716222' and b=='W2':
                    assert float(row['xmin'])>1.11
        for b in range(3):
            for t in (400,1100,1800):
                eps = 1.e-5
                base = signal(z,t,b)
                a,c = [signal(z,t*exp(e/(4+b)),b) for e in (-eps,eps)]
                for i in (0,2):
                    close(base[i+1],(exp(eps)*c[i]-exp(-eps)*a[i])/(2*eps))
    for row in sources.values():
        test_bound(row)
    grid = load('dust-radii-grid')
    assert len(grid)==324
    for trial in grid:
        audit_grid(trial,sources[trial['id'],trial['mode']])
    timings = load('dust-radii-timing')
    assert len(timings)==18
    for row in timings:
        witness(row,sources[row['id'],row['mode']],1,0,True)
    fits = load('dust-radii-fit')
    assert len(fits)==54
    for ex in fits:
        records = [float(w['extent']) for w in grid if w['tmax']=='1800' and w['extent']
                   and all(ex[k]==w[k] for k in ('id','mode','scenario'))]
        assert bool(records)==bool(int(ex['found']))
        if records:
            witness(ex,sources[ex['id'],ex['mode']],*CASES[ex['scenario']])
            close(min(records),max(float(ex['hhi']),float(ex['chi'])))
    assert all((r['id']!='1716222')==bool(int(r['found'])) for r in fits if r['scenario']=='nominal')
    print('6 objects, 18 timing witnesses, 36 energy limits, 324 grids and 54 flux cases OK')


if __name__=='__main__':
    main()
