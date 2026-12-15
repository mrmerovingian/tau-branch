"""Independent integration on each sector. No optimisation package or model import."""
from bisect import bisect_right
from collections import defaultdict
from fractions import Fraction
from math import cos, fsum, isclose, pi, radians, sqrt
from statistics import median

from check_dust_radii import load,signal

ID = '1716222'
ORDER = ('origin','mode','mix','step','n','angle')
POINTS = [r for r in load('echo-six-flux') if r['id']==ID]
BANDS = [int(r['band'][1])-1 for r in POINTS]
TIME = [float(r['mjd']) for r in POINTS]
MED = [median(float(r['adc']) for r,b in zip(POINTS,BANDS) if b==j) for j in range(2)]
SRC = {r['origin']:r for r in load('dust-radii-source')}
RAW = next(r for r in load('dust-radii') if r['id']==ID)


def check(x,y,tol=3.e-8):
    assert isclose(float(x),float(y),rel_tol=tol,abs_tol=tol),(x,y)


def tag(r):
    return tuple(r.get(k,'0') for k in ORDER)


def measures(key,patches):
    origin,mode,_,_,n,angle = key
    width = cos(radians(int(angle)))
    z = float(RAW['z'])
    L = 10**float(SRC[origin]['logL'])
    spectra = [[],[]]
    for row in patches:
        T,b,i = (int(row[k]) for k in ('T','beta','i'))
        cool = (1,.3,.1)[b]*(T/1500)**b
        R = sqrt(L*1.e-7/(16*pi*5.670374419e-8*cool))/(T*T*299792458*86400)
        rt = R*(1+z)
        half = rt*width/int(n)
        centre = rt*(1-width*(1-(2*i+1)/int(n)))
        for j in range(2):
            resp = signal(z,T,b)[2*j+1]
            weight = resp*width/int(n)*float(row['share'])
            spectra[j].append((centre-half,centre+half,weight))
    gain,segments = [],[]
    lag = next(r for r in load('dust-radii') if r['id']==ID and r['mode']==mode)
    for j,spec in enumerate(spectra):
        power = fsum(p for _,_,p in spec)
        gain.append(power*L/(10**float(RAW['logL'])*float(RAW['x'+str(j+1)])))
        check(fsum((l+r)*p/2 for l,r,p in spec)/power,lag['t'+str(j+1)])
        segments.append([(a,b,p/((b-a)*power)) for a,b,p in spec])
    return gain,[[(t-r,t-l,w) for l,r,w in segments[b]] for t,b in zip(TIME,BANDS)]


def positive(terms):
    """Positive integral of a signed combination, by sorting boundary jumps."""
    jumps = []
    for w,segments in terms:
        if not w:
            continue
        for a,b,h in segments:
            jumps.append((a,w*h))
            jumps.append((b,-w*h))
    jumps.sort()
    before = jumps[0][0]
    value = 0.
    area = []
    for t,inc in jumps:
        if value>0 and t>before:
            area.append(value*(t-before))
        before = t
        value += inc
    assert abs(value)<1.e-11
    return fsum(area)


def check_solution(row,cert,path,meas,low,high,floor=0.):
    anchored = cert['model']!='free'
    y = [float(cert['y'+str(i)]) for i in range(len(POINTS))]
    lo = [x+anchored-floor for x in low]
    hi = [x+anchored-floor for x in high]
    numerator = fsum(v*(l if v>=0 else h) for v,l,h in zip(y,lo,hi))
    if anchored:
        assert fsum(y)<1e-11
    else:
        for j in range(2):
            assert abs(fsum(v for v,b in zip(y,BANDS) if b==j))<1e-11
    if row.get('feasible')=='0':
        assert not path and not row['amplitude'] and numerator>0
        # Sweep the open intervals and sum signed active densities without cancellation
        # between unrelated cells. A strictly negative functional separates the cone.
        changes = defaultdict(list)
        for i,parts in enumerate(meas):
            for j,(l,r,w) in enumerate(parts):
                changes[l].append((True,i,j,w))
                changes[r].append((False,i,j,w))
        active = {}
        for t in sorted(changes):
            for add,i,j,w in changes[t]:
                if add:
                    active[i,j]=w*y[i]
                else:
                    del active[i,j]
            assert fsum(active.values())<=1.e-14,(row['case'],t,fsum(active.values()))
        return
    amp = float(row['amplitude'] if cert['model']=='positive' else row[cert['model']])
    denom = positive(zip(y,meas))
    assert numerator>0 and denom>0
    check(numerator/denom,amp,2e-6)

    # Integrate the witness by its piecewise linear primitive, directly in MJD.
    times,levels = zip(*path)
    assert min(levels)==0 and max(levels)==1
    assert all(t<u for t,u in zip(times,times[1:]))
    base = float(cert['base1'])
    if anchored:
        assert base>=0 and not cert['base2']
        check(row['amin'],base+floor)
        check(row['amax'],base+floor+amp)
        bases = (base,base)
    else:
        bases = base,float(cert['base2'])
    integrals = [0.]
    for t,u,v in zip(times,times[1:],levels):
        integrals.append(integrals[-1]+v*(u-t))

    def primitive(t):
        j = max(bisect_right(times,t)-1,0)
        return integrals[j]+levels[j]*(t-times[j])

    for i,parts in enumerate(meas):
        pred = bases[BANDS[i]]+amp*fsum((primitive(r)-primitive(l))*w for l,r,w in parts)
        assert lo[i]-2e-7<=pred<=hi[i]+2e-7,(row['case'],cert['model'],i,pred,lo[i],hi[i])


def optical(k,times,row):
    obs = [p for p in load('echo-optical') if p['id']==ID and p['survey'].endswith('-g')]
    assert len(obs)==68
    for free in (True,False):
        events = []
        for i,r in enumerate(obs):
            t = float(r['mjd'])
            f,d = Fraction(r['flux']),k*Fraction(r['err'])
            q = [v for a,b,v in times if a<=t<b]
            assert len(q)==1
            for v in (set(z for _,_,z in times) if free else q):
                events.extend([((f-d)/v,0,i),((f+d)/v,1,i)])
        hits = defaultdict(int)
        best = 0
        for _,end,i in sorted(events):
            hits[i] += -1 if end else 1
            if not hits[i]:
                del hits[i]
            best = max(best,len(hits))
        assert len(obs)-best==int(row['unassigned' if free else 'missed'])


def check_levels():
    for row in load('echo-amplitude-optical'):
        obs = [p for p in load('echo-optical') if p['id']==ID and p['survey'].endswith(row['group'])]
        k = int(row['k'])
        units = 10000
        data = [(int(Fraction(r['flux'])*units),int(Fraction(r['err'])*units)*k) for r in obs]
        levels = sorted({f+d for f,d in data})
        missed = min(sum(min(abs(f-u),abs(f-v))>d for f,d in data) for u in levels for v in levels)
        assert len(data)==int(row['n']) and missed==int(row['missed'])
        # Minimum cover size by dynamic programming on the ordered right endpoints.
        intervals = sorted((f+d,f-d) for f,d in data)
        costs = [0]
        for i,(right,_) in enumerate(intervals):
            costs.append(1+min(costs[j] for j in range(i+1)
                               if max(x[1] for x in intervals[j:i+1])<=intervals[j][0]))
        assert costs[-1]==int(row['required'])


def thermal(rows,groups):
    flux = load('echo-amplitude-flux')
    paths = load('echo-amplitude-thermal-path')
    examples = load('echo-amplitude-thermal')
    assert {r['case'] for r in examples}=={'76','77','82','83'} and len(flux)==124
    for r in examples:
        row, = [p for p in rows if p['case']==r['case']]
        angle,k = int(r['angle']),int(r['k'])
        assert row['angle']==r['angle'] and row['k']==r['k'] and row['mode']=='jav'
        times = [(float(p['start']),float(p['end']),Fraction(p['level']))
                 for p in paths if r['case']==p['case']]
        assert {x for _,_,x in times}=={Fraction(r['low']),Fraction(r['high'])}
        assert all(b==c and q!=u for (a,b,q),(c,d,u) in zip(times,times[1:]))
        durations = [b-a for a,b,_ in times]
        check(r['shortest'],min(durations))
        check(r['median'],median(durations))
        assert len(times)-1==int(r['changes']) and min(durations)>0
        check(r['amplitude'],float(r['high'])-float(r['low']))
        optical(k,times,r)
        # Each sector's measured contribution is computed from actual geometric
        # overlaps with the high plateaus, evaluating the Planck law at both levels.
        L = 10**float(SRC[row['origin']]['logL'])
        z = float(RAW['z'])
        width = cos(radians(angle))
        n = int(row['n'])
        low,high = float(r['low']),float(r['high'])
        hot = [(a,b) for a,b,x in times if x==Fraction(r['high'])]
        peak = 0.
        pred = [MED[j] for j in BANDS]
        for p in groups[tag(row)]:
            T,b,i = (int(p[key]) for key in ('T','beta','i'))
            cool = (1,.3,.1)[b]*(T/1500)**b
            scale = sqrt(L*1.e-7/(16*pi*5.670374419e-8*cool))/(T*T*299792458*86400)
            first,last = [(1-width+2*width*j/n)*scale*(1+z) for j in (i,i+1)]
            amount = float(p['share'])*width/n
            peak = max(peak,T*high**(1/(4+b)))
            for j,(t,band) in enumerate(zip(TIME,BANDS)):
                l,u = t-last,t-first
                assert times[0][0]<=l and u<=times[-1][1]
                w = sum(max(0,min(u,e)-max(l,a)) for a,e in hot)/(u-l)
                def power(q):
                    return q*signal(z,T*q**(1/(4+b)),b)[2*band]
                X = float(RAW['x'+str(band+1)])*10**float(RAW['logL'])/L
                pred[j] += MED[band]*amount*((1-w)*power(low)+w*power(high)-power(1))/X
        check(peak,r['tmax'])
        subset = [p for p in flux if p['case']==r['case']]
        assert len(subset)==31
        worst = 0.
        for j,(line,p,value) in enumerate(zip(subset,POINTS,pred)):
            assert int(line['i'])==j and all(p[k]==line[k] for k in ('mjd','band','adc','adc_err'))
            check(value,line['fit'])
            residual = (value-float(p['adc']))/float(p['adc_err'])
            check(residual,line['residual'])
            worst = max(worst,abs(residual))
        check(worst,r['worst'])
        assert worst<k and (peak<1800)==(angle==30)
    check_levels()


def main():
    assert len(POINTS)==31 and BANDS.count(0)==15
    groups,paths = defaultdict(list),defaultdict(list)
    for name in ('patches','sectors'):
        for p in load('dust-radii-'+name):
            groups[tag(p)].append(p)
    assert len(groups)==39
    for r in load('echo-amplitude-path'):
        paths[r['case'],r['model']].append((float(r['mjd']),float(r['level'])))
    certs = {(r['case'],r['model']):r for r in load('echo-amplitude-proof')}
    extras = {r['case']:r for r in load('echo-amplitude-positive')}
    extra_certs = {r['case']:r for r in load('echo-amplitude-positive-proof')}
    extra_paths = defaultdict(list)
    for r in load('echo-amplitude-positive-path'):
        extra_paths[r['case']].append((float(r['mjd']),float(r['level'])))
    rows = load('echo-amplitude')
    assert len(rows)==117 and len(certs)==234 and len(paths)==234
    assert {int(r['case']) for r in rows}==set(range(117))
    for key,patches in groups.items():
        gain,meas = measures(key,patches)
        pairs = [(i,j,positive([(1,meas[i]),(-1,meas[j])])) for i in range(31)
                 for j in range(31) if BANDS[i]==BANDS[j] and float(POINTS[i]['adc'])>float(POINTS[j]['adc'])]
        z = float(RAW['z'])
        coeff = [signal(z,int(p['T']),int(p['beta'])) for p in patches]
        floor = max(0.,max(1-min(a/b,c/d) for a,b,c,d in coeff))
        subset = [r for r in rows if tag(r)==key]
        assert {int(r['k']) for r in subset}=={0,1,2}
        for row in subset:
            k = int(row['k'])
            for j in (0,1):
                check(gain[j],row['g'+str(j+1)])
            def limits(sign):
                return [((float(p['adc'])+sign*k*float(p['adc_err']))/MED[b]-1)/gain[b]
                        for p,b in zip(POINTS,BANDS)]
            low,high = limits(-1),limits(1)
            value,i,j = max(((low[i]-high[j])/mass,i,j) for i,j,mass in pairs)
            check(row['pair'],value)
            assert (i,j)==(int(row['pair_i']),int(row['pair_j']))
            assert value<=float(row['free'])+1.e-7<=float(row['anchored'])+2.e-7
            for model in ('free','anchored'):
                label = row['case'],model
                check_solution(row,certs.pop(label),paths.pop(label),meas,low,high)
            cid = row['case']
            extra = extras.pop(cid)
            check(extra['floor'],floor)
            if extra['reuse']=='1':
                assert float(row['amin'])>=floor and extra['feasible']=='1'
                for k1,k2 in [('amplitude','anchored'),('amin','amin'),('amax','amax')]:
                    check(extra[k1],row[k2])
            else:
                check_solution(extra,extra_certs.pop(cid),extra_paths.pop(cid,[]),meas,low,high,floor)
    assert not paths and not certs
    assert not extras and not extra_paths and not extra_certs
    thermal(rows,groups)
    print('39 maps, 117 pairwise, 351 full linear tests, 4 exact thermal paths and optical counts OK')


if __name__=='__main__':
    main()
