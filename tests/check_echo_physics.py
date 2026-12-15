"""Independent checks of WISE powers, envelope coverage and constructive examples."""
import csv
from functools import lru_cache
from hashlib import sha256
from itertools import combinations
from math import exp,expm1,fsum,isclose,log,log10,pi,sqrt
from pathlib import Path

DATA = Path(__file__).resolve().parents[1]/'data'
OBJECTS = {
    'J1028+2351': (.174,8.29,.05,(-1.80,-2.09,-1.89),(.05,.09,.05),13,17),
    'J1053+3024': (.249,8.76,.03,(-1.96,-2.23,-2.21),(.03,.03,.03),16,20)}
BANDS = ('W1','W2')
TILTS = [0,.1,.2,.3,.4]


def read(name):
    with (DATA/(name+'.csv')).open(encoding='utf-8') as f:
        return list(csv.DictReader(f))


def near(expected,actual,tol=2e-10):
    assert isclose(expected,float(actual),rel_tol=tol,abs_tol=1e-14), (expected,actual)


@lru_cache(None)
def denom(a,b):
    # ln Gamma(a) lower bound by Stirling series after the negative term,
    # and zeta(b) by partial sum plus integral.
    lg = (a-.5)*log(a)-a+.5*log(2*pi)+1/(12*a)-1/(360*a**3)
    zz = sum(j**-b for j in range(1,16))+16**(1-b)/(b-1)
    return exp(lg)*zz


def check_limit(span,s,cap):
    # Re-cover a different box without using fitted maximisers or the solver.
    # The tangent to log(x) gives an independent upper bound on x^p exp(-x).
    u0,v0 = .0001,92.
    assert cap>u0**3/6 and cap>v0**6*exp(-v0)/5
    stack = [(u0,v0,4.,6.)]
    while stack:
        u,v,a,b = stack.pop()
        c = exp(log(10)*span/a)
        k = 1-(1+s)*exp(v*(1-c))*expm1(-v)/expm1(-v*c)+1.e-12
        if k<=0:
            continue
        p = (u+v)/2
        ln = log(p)-1
        d,e = a/p-1,b/p-1
        top = max(a*ln+d*(u if d<0 else v), b*ln+e*(u if e<0 else v))
        upper = k*exp(top)/(-expm1(-u)*denom(a,b))
        if upper*1.000001<cap:
            continue
        assert (v-u)+(b-a)>1e-9
        if v-u>1.25*(b-a):
            stack += [(u,p,a,b),(p,v,a,b)]
        else:
            q = (a+b)/2
            stack += [(u,v,a,q),(u,v,q,b)]


def distance(z):
    # Recompute by midpoint rule in scale factor rather than redshift.
    n = 65536
    a = 1/(1+z)
    h = (1-a)/n
    f = lambda x: (.30966*x+.69034*x**4)**(-.5)
    return (1+z)*299792.458/67.66*h*fsum(f(a+(i+.5)*h) for i in range(n))


def grid():
    assert sha256((DATA/'echo-physics-rsr.csv').read_bytes().replace(b'\r\n',b'\n')).hexdigest()==(
        'bbea9080b5c1c50b1bc480c0734d1189dedd1f3b0f7100b0262404c07c10524b')
    for band in BANDS:
        rows = [r for r in read('echo-physics-rsr') if r['band']==band]
        assert len(rows)==(398 if band=='W1' else 548)
        assert all(float(r['um'])==(i+253)/100 for i,r in enumerate(rows))
        wl = [float(r['um']) for r in rows]
        counts = [float(r['qe'])/x for x,r in zip(wl,rows)]
        counts[0] *= .5
        counts[-1] *= .5
        weights = [v/sum(counts) for v in counts]
        yield band,list(zip(wl,weights))


def nu_data(name,fs):
    z,_,_,_,_,start,end = OBJECTS[name]
    d = distance(z)
    obs = [q for q in read('infrared') if q['name']==name and int(q['visit']) in (start,end)]
    assert len(obs)==2
    for band,rsr in fs.items():
        nu = 2.99792458e14/fsum(w*x for x,w in rsr)
        jy = {'W1':306.682,'W2':170.663}[band]
        a = 4*pi*(d*3.0856775814913673e22)**2*nu*jy*1e-26/1e36
        bright,faint = obs
        for e in ('raw','0','0.02','0.05'):
            if e=='raw':
                m = [float(q['w'+band[-1]]) for q in obs]
            else:
                m = [float(bright['hi'+band[-1]])+float(e),float(faint['lo'+band[-1]])-float(e)]
            yield (name,band,e),tuple(a/10**(.4*x) for x in m)


def cases(name,model):
    _,mass,err,ratios,errors,_,_ = OBJECTS[name]
    k = {'all':0,'recent':0,'recent1':1,'recent2':2}[model]
    start = 0 if model=='all' else 1
    scale = 1.26e38*10**(mass+k*err)
    low = min(10**(v-k*e) for v,e in zip(ratios[start:],errors[start:]))
    high = max(10**(v+k*e) for v,e in zip(ratios[start:],errors[start:]))
    return scale*low,scale*high


def check_fit(row,fs,nu):
    n = row['name']
    z,_,_,_,_,st,en = OBJECTS[n]
    low,high = cases(n,'all')
    a,b,c,d,h,u,t,star = (float(row[k]) for k in (
        'T_hot','T_low','T_cool','cover','cover_cool','mu','hot_lo','star'))
    near(low/high,(b/a)**5)
    assert 0<c<b<a<2000 and min(d,h,star)>0 and -1+2*h<u-d<u+d<1
    for i,(band,rsr) in enumerate(fs.items()):
        def model(T,j):
            # Integrate emitted L_nu in the rest frame and redshift it, then
            # average in the observed band with photon-counting weights.
            N = pi**4/15 if j==4 else 24.886266123440878
            total = 0.
            for um,w in rsr:
                freq = 299792458e6*(1+z)/um
                x = freq*6.62607015e-34/(1.380649e-23*T)
                total += w*(1+z)*x**j/(freq*expm1(x)*N)
            return total*299792458e6/sum(um*w for um,w in rsr)
        static = (h*model(c,5)+star*model(4000,4))*high/1e43
        obs0,obs1 = nu[n,band,'raw']
        near(obs0,static+d*model(a,5)*high/1e43)
        near(obs1,static+d*model(b,5)*low/1e43)
        near(static/obs0,row['background'+str(i+1)])
    def lag(temp):
        power = high*1e-7
        r = sqrt(power/(16*pi*5.670374419e-8*temp**4*(temp/2400)))
        return r/299792458/86400*(1+z)
    near(lag(a)*(1-u-d),t)
    near(lag(a)*(1-u+d),row['hot_hi'])
    near(lag(c)*2*(1-h),row['cool_lo'])
    near(lag(c)*2,row['cool_hi'])
    spec, = [q for q in read('reactivation-spectra') if q['name']==n]
    times = [float(spec[f'mjd{j}']) for j in (1,2,3)]
    epochs = [float(q['mjd']) for q in read('infrared') if q['name']==n]
    times_in = [float(q['mjd']) for q in read('infrared-observed') if q['name']==n and q['idx']=='0']
    assert all(min(abs(v-m) for m in epochs)<10 for v in times_in)
    # Stronger than needed: both response support intervals on the two visits,
    # extended by 10 days, and all three spectroscopic dates are pairwise disjoint.
    segments = [(x-1,x+1) for x in times]
    for moment in (epochs[st-1],epochs[en-1]):
        for kind in ('hot','cool'):
            segments.append((moment-10-float(row[kind+'_hi']),moment+10-float(row[kind+'_lo'])))
    assert all(b<c or d<a for (a,b),(c,d) in combinations(segments,2))


def main():
    caps = {(float(r['span']),float(r['s'])):float(r['limit']) for r in read('echo-physics-bounds')}
    assert len(caps)==40
    for (span,s),cap in caps.items():
        check_limit(span,s,cap)
    print('40 continuous bounds verified')
    fs = dict(grid())
    nu = dict(kv for n in OBJECTS for kv in nu_data(n,fs))
    rows = read('echo-physics')
    assert len({tuple(r[k] for k in ('name','band','model','e')) for r in rows})==len(rows)==64
    for r in rows:
        n = r['name']
        z,_,_,_,_,st,en = OBJECTS[n]
        assert (int(r['start']),int(r['end']))==(st,en)
        near(distance(z),r['dl'])
        l,h = cases(n,r['model'])
        span = round(log10(h/l),8)
        near(span,r['span'])
        near(log10(l),r['logmin'])
        near(log10(h),r['logmax'])
        x,y = nu[n,r['band'],r['e']]
        near(x,r['bright'])
        near(y,r['faint'])
        s = float(r['s'])
        near(caps[span,s],r['limit'])
        terms = [(max(0,x-y-y*t),caps[span,t]*h*1e-43) for t in TILTS]
        near(max(a/b for a,b in terms),r['cmin'])
        near(max(0,x-(1+s)*y)/(caps[span,s]*h*1e-43),r['cmin'])
        near(terms[0][0]/terms[0][1],r['c0'])
        near(max([0]+[(a-b)/x for a,b in terms]),r['direct'])
    delays = read('echo-physics-lag')
    assert len(delays)==12
    for r in delays:
        z,mass,_,ratios,_,_,_ = OBJECTS[r['name']]
        k,alpha,sig = (2.66,.39,.19) if r['band']=='W1' else (2.76,.33,.18)
        L = 1.26e38*10**mass * 10**ratios[int(r['epoch'])-1]
        near(log10(L),r['logL'])
        for key,offset in [('lag',0),('lo',-sig),('hi',sig)]:
            near((1+z)**.38*10**(k+offset)*(L/(10**45.7))**alpha,r[key])
    fits = read('echo-physics-fit')
    assert len(fits)==2
    for row in fits:
        check_fit(row,fs,nu)
    print('64 energy tests, 12 lag estimates and 2 two-visit constructions OK')


if __name__=='__main__':
    main()
