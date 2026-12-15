"""Verify grid extrema by feasibility on enlarged angular intervals, without analysis code."""
from itertools import product
from statistics import median
from check_dust_radii import close, lagday, load, signal


def profiles(source, lag):
    """Use SI filter integrals and solve for time moments before testing any covers."""
    z = float(lag['z'])
    L = 10**float(source['logL'])
    factor = L/10**float(lag['logL'])
    close(factor,source['relative'])
    x, y = (float(lag['x'+i])/factor for i in '12')
    close(y,source['x2'])
    t, u = int(lag['t1']), int(lag['t2'])
    for beta in (0,1,2):
        for cold in range(400,1800,25):
            c,g,d,j = signal(z,cold,beta)
            rc = lagday(cold,beta,L)*(1+z)
            for hot in range(max(cold+25,1000),1801,25):
                a,e,b,h = signal(z,hot,beta)
                rh = lagday(hot,beta,L)*(1+z)
                left = (x-y*c/d)/(a-b*c/d)
                right = (y-left*b)/d
                if min(left,right)<=0:
                    continue
                p = (left*e+right*g)*t
                q = (left*h+right*j)*u
                dh = (p-g*q/j)/((e-h*g/j)*left)
                dc = (q-h*dh*left)/(j*right)
                yield (beta,hot,cold), (dh/rh,dc/rc,left,right,dh,dc)


def allowed(entry,f,m):
    # Work in delay / redshifted radius = 1 - cos(angle). f=0 tests the open limit.
    x,y,l,r,_,_ = entry
    a,b = sorted(((x-f*l-m,x+f*l+m),(y-f*r-m,y+f*r+m)))
    return 0<a[0] and a[1]<b[0] and b[1]<2 and f*(l+r)<=1


def main():
    sources = {r['origin']:r for r in load('dust-radii-source') if r['id']=='1716222'}
    lags = {r['mode']:r for r in load('dust-radii') if r['id']=='1716222'}
    rows = load('dust-fraction')
    table = {(r['origin'],r['mode'],float(r['margin'])):r for r in rows}
    assert len(rows)==24 and set(table)==set(product(sources,lags,(0.,.05)))
    assert all(r['id']=='1716222' for r in rows)
    for origin,mode in product(sources,lags):
        all_pairs = dict(profiles(sources[origin],lags[mode]))
        for margin in (0.,.05):
            row = table[origin,mode,margin]
            f = float(row['f'])
            close(1-f,row['bg'])
            assert 0<f<=1
            feasible = [p for p in all_pairs.values() if allowed(p,0,margin)]
            assert len(feasible)==int(row['n'])>0
            key = tuple(int(row[k]) for k in ('beta','th','tc'))
            winner = all_pairs[key]
            x,y,l,r,dh,dc = winner
            for k,value in zip(('ch','cc','muh','muc','dh','dc'),(f*l,f*r,1-x,1-y,dh,dc)):
                close(value,row[k])
            # Witness on the interior side, and every grid point ruled out on the other side.
            assert allowed(winner,f-1e-8,margin)
            if f<1:
                assert not any(allowed(p,f+1e-8,margin) for p in all_pairs.values())
            else:
                assert allowed(winner,1,margin)
            slack = dict(hot=min(x,2-x)-l*f-margin,cold=min(y,2-y)-r*f-margin,
                         gap=abs(x-y)-(l+r)*f-2*margin,unit=1-f,total=1-(l+r)*f)
            assert abs(slack[row['active']])<1e-8
    bg = float(table['Mandal','adc',.05]['bg'])
    for band,bound in [('W1',15.06),('W2',10.12)]:
        flux = [float(r['adc']) for r in load('echo-six-flux')
                if r['id']=='1716222' and r['band']==band]
        floor = bg*median(flux)
        assert floor<min(flux) and (max(flux)-floor)/(min(flux)-floor)>bound
    print('24 common-background grid extrema, witness belts and residual contrasts OK')


if __name__=='__main__':
    main()
