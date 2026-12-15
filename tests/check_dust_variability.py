"""Reconstruct the fluxes, then exclude lower ratios on intervals of observed colour."""
from itertools import product
from math import inf
from statistics import median
from check_dust_radii import close, load, signal, lagday

ID = '1716222'


def box(data,k):
    pts = [(float(r['adc']),float(r['adc_err'])) for r in data]
    l,u = zip(*[(p-k*e,p+k*e) for p,e in pts])
    i = len(l)//2
    h,H = min(u),max(l)
    return dict(l=l,u=u,obs=median(p for p,e in pts),low=median(l),high=median(u),h=h,H=H,
                a=sorted(l)[i],b=sorted(u,reverse=True)[i],
                constant=max((p-q)/(e+d) for p,e in pts for q,d in pts))


def reconstruct(a,m):
    # Clip individual intervals, then bisect the interpolation to attain the exact median.
    minval = min(m,a['h'],2*m-a['a'])
    maxval = max(m,a['H'],2*m-a['b'])
    assert minval<=maxval+1.e-12
    def series(t):
        return [(1-t)*max(x,minval)+t*min(y,maxval) for x,y in zip(a['l'],a['u'])]
    lo,hi = 0.,1.
    for _ in range(50):
        t = (lo+hi)/2
        if median(series(t))>m:
            hi = t
        else:
            lo = t
    fit = series(lo)
    close(median(fit),m)
    assert all(x-1.e-12<=v<=y+1.e-12 for x,y,v in zip(a['l'],a['u'],fit))
    close(min(fit),minval)
    close(max(fit),maxval)
    return fit


def witness(row,src,lag,profile,boxes,j):
    z = float(lag['z'])
    L = 10**float(src['logL'])
    scale = L/10**float(lag['logL'])
    beta = int(row['beta'])
    assert beta in range(3)
    th,tc = int(row['th']),int(row['tc'])
    assert th in range(1000,1801,25) and tc in range(400,th,25)
    angle = float(row['margin'])
    terms = []
    for tag in ('h','c'):
        t = int(row['t'+tag])
        f = float(row['c'+tag])
        mu = float(row['mu'+tag])
        assert 0<f and abs(mu)+f+angle<1+1.e-10
        terms.append((f,(1-mu)*(1+z)*lagday(t,beta,L),signal(z,t,beta)))
    assert sum(f for f,_,_ in terms)+2*angle<abs(float(row['muh'])-float(row['muc']))+1e-10
    close(row['nominal_bg'],profile['bg'])
    a = boxes[j]
    for key in ('low','high','constant'):
        close(row[{'low':'med_lo','high':'med_hi','constant':'constant'}[key]],a[key])
    close(row['span'],max(0,a['H']-a['h']))
    close(row['safe'],min(x/median(a['u'][:i]+(x,)+a['u'][i+1:]) for i,x in enumerate(a['l'])))
    if a['low']==a['high']:
        close(row['possible'],a['h']/a['obs'])
    else:
        assert a['a']<=a['h']<=a['b']
        close(row['possible'],1.)
    original = reconstruct(a,a['obs'])
    bg = a['obs']*float(profile['bg'])
    close((max(original)-bg)/(min(original)-bg),row['ratio_fixed'])
    assert 1<=float(row['ratio_lo'])<=float(row['ratio_hi'])<=float(row['ratio_lo'])+1.001e-5
    for b in (0,1):
        m = float(row['med' if j==b else 'other'])
        v = str(b+1)
        flows = [f*s[2*b] for f,_,s in terms]
        weights = [f*s[2*b+1] for f,_,s in terms]
        close(sum(w*d for w,(_,d,_) in zip(weights,terms))/sum(weights),lag['t'+v])
        g = float(row['bg'])
        assert 0<=g<1
        close(sum(flows)*scale*float(lag['m'+v])/float(lag['x'+v]),(1-g)*m)
        residual = [x-g*m for x in reconstruct(boxes[b],m)]
        assert min(residual)>0
        if j==b:
            close(max(residual)/min(residual),row['ratio_hi'])


def maybe(a,target,lo,hi,dust):
    # Each affine piece of the maximum must obey v - R*t + (R-1)*background <= 0
    # for each affine piece of the minimum and the lower bound on the background.
    for p,q in ((0,a['H']),(1,0),(2,-a['b'])):
        for r,s in ((0,a['h']),(1,0),(2,-a['a'])):
            for i,k in ((0,0),(1,-dust)):
                slope = p-target*r+(target-1)*i
                rhs = target*s-q-(target-1)*k
                if abs(slope)<1e-12:
                    if rhs< -1e-11:
                        return False
                elif slope>0:
                    hi = min(hi,rhs/slope)
                else:
                    lo = max(lo,rhs/slope)
                if lo>hi+1e-11:
                    return False
    return True


def exclude(row,src,lag,boxes,j):
    # Independently subdivide z = median(W2)/median(W1), using the SI-based test library.
    target = float(row['ratio_lo'])-5.e-7
    if target<=1:
        return
    a,b = boxes[j],boxes[1-j]
    colour = boxes[1]['low']/boxes[0]['high'],boxes[1]['high']/boxes[0]['low']
    L = 10**float(src['logL'])
    redshift = float(lag['z'])
    unit = 10**float(lag['logL'])/L
    X,Y = (unit*float(lag['x'+t])/float(lag['m'+t]) for t in '12')
    t1,t2 = float(lag['t1']),float(lag['t2'])
    m = float(row['margin'])
    for beta in range(3):
        times = {t:(1+redshift)*lagday(t,beta,L) for t in range(400,1801,25)}
        for cold in range(400,1800,25):
            c,u,d,v = signal(redshift,cold,beta)
            for hot in range(max(1000,cold+25),1801,25):
                h,r,k,s = signal(redshift,hot,beta)
                det = h*d-c*k
                assert det>0 and r*v>s*u
                def edge(z):
                    left,right = (d*X-c*Y*z)/det,(h*Y*z-k*X)/det
                    p,q = t1*(r*left+u*right),t2*(s*left+v*right)
                    # Delays in units of each radius. Both decrease with the colour.
                    x = (p*v-q*u)/((r*v-s*u)*left*times[hot]) if left>0 else -inf
                    y = (q*r-p*s)/((r*v-s*u)*right*times[cold]) if right>0 else inf
                    return left,right,x,y
                stack = [colour]
                while stack:
                    l,w = stack.pop()
                    hi,cc,xmax,ymax = edge(l)
                    hh,ci,xmin,ymin = edge(w)
                    if hi<=0 or ci<=0 or min(xmax,ymax)<=m or max(xmin,ymin)>=2-m:
                        continue
                    # A feasible nonnegative mixture must also deliver unit-band power X.
                    total = max(min(hi+cc,hh+ci),X/max(h,c),Y*l/max(k,d))
                    cap = 1/total
                    if hh>0:
                        cap = min(cap,(min(xmax,2-xmin)-m)/hh)
                    if cc>0:
                        cap = min(cap,(min(ymax,2-ymin)-m)/cc)
                    cap = min(cap,(max(xmax-ymin,ymax-xmin)-2*m)/total)
                    if cap<=0:
                        continue
                    if j:
                        cap *= w
                        l2,w2 = 1/w,1/l
                    else:
                        l2,w2 = l,w
                    lo,hi = max(a['low'],b['low']/w2),min(a['high'],b['high']/l2)
                    if not maybe(a,target,lo,hi,cap):
                        continue
                    mid = (l+w)/2
                    assert l<mid<w,(row,hot,cold,beta,l,w,cap)
                    stack.extend(((l,mid),(mid,w)))


def main():
    rows = load('dust-variability')
    bands = ('W1','W2')
    keys = set(product(('Mandal','Rakshit'),('adc','jav','gap'),(0.,.05),(0,1,2),bands))
    flux = [r for r in load('echo-six-flux') if r['id']==ID]
    lag = {r['mode']:r for r in load('dust-radii') if r['id']==ID}
    src = {r['origin']:r for r in load('dust-radii-source')}
    base = {(r['origin'],r['mode'],float(r['margin'])):r for r in load('dust-fraction')}
    for row in rows:
        assert row['id']==ID
        org,mode,m,k,band = row['origin'],row['mode'],float(row['margin']),int(row['k']),row['band']
        keys.remove((org,mode,m,k,band))
        boxes = [box([r for r in flux if r['band']==b],k) for b in bands]
        j = bands.index(band)
        witness(row,src[org],lag[mode],base[org,mode,m],boxes,j)
        exclude(row,src[org],lag[mode],boxes,j)
    assert not keys
    print('All 72 bandwise intervals checked independently, both light curves reconstructed')


if __name__=='__main__':
    main()
