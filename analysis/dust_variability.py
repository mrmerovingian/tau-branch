"""Profile the residual peak/trough over all true medians in measurement boxes."""
from csv import DictWriter
from math import inf
from statistics import median
from dust_radii import DATA, heat, radius, records

ID = '1716222'
TOL = 1.e-5


def boxes(k):
    rows = [r for r in records('echo-six-flux') if r['id']==ID]
    result = []
    for band in ('W1','W2'):
        pts = [(float(r['adc']),float(r['adc_err'])) for r in rows if r['band']==band]
        x = sorted(p-k*e for p,e in pts)
        y = sorted(p+k*e for p,e in pts)
        h,H = min(y), max(x)
        a,b = x[len(x)//2], y[(len(x)-1)//2]
        if k:
            assert a<=h<=b
        # Worst and best possible nonnegativity ceilings for a fraction of the true median.
        lo = min(v-k*e for v,e in pts)
        floors = [v-k*e for v,e in pts]
        upper = [v+k*e for v,e in pts]
        upper[floors.index(lo)] = lo
        assert median(upper)==median(y)
        result.append(dict(band=band, obs=median(p for p,e in pts), low=median(x),high=median(y),
                           h=h,H=H,a=a,b=b,span=max(0.,H-h),
                           safe=lo/median(y),possible=h/median(max(item,h) for item in x),
                           constant=max((p-q)/(e+d) for p,e in pts for q,d in pts)))
    return result


def extremes(box,m):
    return min(box['h'],m,2*m-box['a']),max(box['H'],m,2*m-box['b'])


def ratio(box,m,dust):
    lo,hi = extremes(box,m)
    room = lo-m+min(m,dust)
    return 1+(hi-lo)/room if room>0 else inf


def gap_from_zero(a,b):
    return max(0.,a,-b)


def optimum(lag,source,obj,margin,idx,seed):
    # Parameter t is the ratio of cold to hot covering. The projected colour is increasing.
    L = 10**float(source['logL'])
    z = float(lag['z'])
    lag1 = float(lag['t1'])
    dt = float(lag['t2'])-lag1
    q1,q2 = [float(source['relative'])*float(lag['m'+b])/float(lag['x'+b]) for b in '12']
    a,b = obj[idx],obj[1-idx]
    low, high = obj[1]['low']/obj[0]['high'], obj[1]['high']/obj[0]['low']
    winner = seed
    best = seed['ratio_hi']
    for beta in range(3):
        grid = {}
        for temp in range(400,1801,25):
            p,u,q,v = heat(z,temp,beta)
            grid[temp] = (p*q1,u,q*q2,v,(1+z)*radius(L,temp,beta))
        for th in range(1000,1801,25):
            h1,u,h2,v,rh = grid[th]
            for tc in range(400,th,25):
                c1,w,c2,y,rc = grid[tc]
                if h2/h1>=high or c2/c1<=low:
                    continue
                assert h2/h1<c2/c1 and u*y>v*w
                # mu_hot = p + q*t, mu_cold = s - d/t
                step = dt/(u*y-v*w)
                p = 1-(lag1-step*w*v)/rh
                q = step*w*y/rh
                s = 1-(lag1+step*u*y)/rc
                d = step*u*v/rc
                if s<=margin-1 or p>=1-margin:
                    continue
                left = max(d/(s+1-margin),(margin-1-p)/q)
                right = (1-margin-p)/q
                if s>1-margin:
                    right = min(right,d/(s+margin-1))
                if h2/h1<low:
                    left = max(left,(low*h1-h2)/(c2-low*c1))
                if c2/c1>high:
                    right = min(right,(high*h1-h2)/(c2-high*c1))
                if left>=right:
                    continue
                stack = [(left,right)]
                while stack:
                    l,r = stack.pop()
                    ml,mr = p+q*l,p+q*r
                    nl,nr = s-d/l,s-d/r
                    # Outer enclosure of the hot covering, then of the dust flux.
                    cap = min(1/(1+l),1-margin-gap_from_zero(ml,mr),
                              (1-margin-gap_from_zero(nl,nr))/l,
                              (max(mr-nl,nr-ml)-2*margin)/(1+l))
                    if cap<=0:
                        continue
                    zl,zr = (h2+c2*l)/(h1+c1*l),(h2+c2*r)/(h1+c1*r)
                    if idx:
                        zl,zr = 1/zr,1/zl
                    envelope = cap*(h2+c2*r if idx else h1+c1*r)
                    lowm,highm = max(a['low'],b['low']/zr),min(a['high'],b['high']/zl,b['h']/zl+envelope)
                    if lowm>highm+1.e-13:
                        continue
                    m = max(lowm,min(a['h'],highm))
                    bound = ratio(a,m,envelope)
                    if bound>=best-.8*TOL:
                        continue
                    t = (l+r)/2
                    mu,nu = p+q*t,s-d/t
                    cover = min(1/(1+t),1-margin-abs(mu),(1-margin-abs(nu))/t,
                                (abs(mu-nu)-2*margin)/(1+t))
                    if cover>0:
                        flux,other = h1+c1*t,h2+c2*t
                        if idx:
                            flux,other = other,flux
                        colour = other/flux
                        upper = min(a['high'],b['high']/colour,b['h']/colour+(1-2e-10)*cover*flux)
                        lower = max(a['low'],b['low']/colour)
                        if lower<=upper:
                            m = min(upper,max(lower,a['h']))
                            n = m*colour
                            # Leave strict clearance even for an active angular constraint.
                            ch = min((1-1e-10)*cover,m/flux)
                            bg = max(0.,1-ch*flux/m)
                            value = ratio(a,m,ch*flux)
                            if value<best and extremes(b,n)[0]>bg*n:
                                best = value
                                winner = dict(ratio_hi=best, med=m, other=n, bg=bg, beta=beta,
                                              th=th,tc=tc,ch=ch,cc=t*ch,muh=mu,muc=nu)
                    if bound<best-.8*TOL:
                        if l<t<r:
                            stack.extend(((l,t),(t,r)))
                        else:
                            assert bound>=best-TOL, (source['origin'],lag['mode'],idx,bound,best)
    assert winner
    return dict(ratio_lo=max(1.,best-TOL),**winner)


def main():
    lags = {r['mode']:r for r in records('dust-radii') if r['id']==ID}
    lum = {r['origin']:r for r in records('dust-radii-source')}
    out = []
    for row in records('dust-fraction'):
        orig,mode,margin = row['origin'],row['mode'],float(row['margin'])
        if orig not in ('Mandal','Rakshit'):
            continue
        g = float(row['bg'])
        for k in (0,1,2):
            pair = boxes(k)
            for i,a in enumerate(pair):
                nominal = ratio(a,a['obs'],a['obs']*(1-g))
                # The exact-input point is also an admissible seed for a wider box.
                f = 1-g
                eps = 1-1e-10
                seed = dict(ratio_hi=ratio(a,a['obs'],eps*f*a['obs']),
                            med=a['obs'],other=pair[1-i]['obs'],bg=1-eps*f,
                            beta=row['beta'],th=row['th'],tc=row['tc'],
                            ch=eps*float(row['ch']),cc=eps*float(row['cc']),
                            muh=row['muh'],muc=row['muc'])
                if k:
                    fit = optimum(lags[mode],lum[orig],pair,margin,i,seed)
                else:
                    fit = dict(ratio_lo=nominal,**seed)
                out.append(dict(id=ID,origin=orig,mode=mode,margin=margin,k=k,band=a['band'],
                                span=a['span'],constant=a['constant'],med_lo=a['low'],med_hi=a['high'],
                                nominal_bg=g,ratio_fixed=nominal,**fit,safe=a['safe'],possible=a['possible']))
    with (DATA/'dust-variability.csv').open('w',newline='',encoding='utf-8') as stream:
        writer = DictWriter(stream,fieldnames=out[0].keys(),lineterminator='\n')
        writer.writeheader()
        writer.writerows(out)
    print(len(out),'bandwise bounds and witnesses')


if __name__=='__main__':
    main()
