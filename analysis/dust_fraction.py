"""Infimum of a common constant fraction in W1 and W2 for the 1716222 belt grid."""
from csv import DictWriter
from dust_radii import DATA, LIMIT, heat, radius, records

ID = '1716222'


def solve(source, lag, margin):
    z = float(lag['z'])
    L = 10**float(source['logL'])
    scale = float(source['relative'])
    x, y = (float(lag['x'+b])/scale for b in ('1', '2'))
    t, u = (int(lag['t'+b]) for b in ('1', '2'))
    best, count = None, 0
    for beta in range(3):
        days = {T: (1+z)*radius(L,T,beta) for T in range(400,LIMIT+1,25)}
        for th in range(1000,LIMIT+1,25):
            h1,a1,h2,a2 = heat(z,th,beta)
            for tc in range(400,th,25):
                c1,b1,c2,b2 = heat(z,tc,beta)
                det = h1*c2-h2*c1
                ch, cc = (x*c2-y*c1)/det, (h1*y-h2*x)/det
                if min(ch,cc)<=0:
                    continue
                w1 = cc*b1/(ch*a1+cc*b1)
                w2 = cc*b2/(ch*a2+cc*b2)
                assert w2>w1
                dh = t-w1*(u-t)/(w2-w1)
                dc = t+(1-w1)*(u-t)/(w2-w1)
                muh, muc = 1-dh/days[th], 1-dc/days[tc]
                bounds = dict(unit=1., total=1/(ch+cc),
                              hot=(1-margin-abs(muh))/ch,
                              cold=(1-margin-abs(muc))/cc,
                              gap=(abs(muh-muc)-2*margin)/(ch+cc))
                active = min(bounds,key=bounds.get)
                f = bounds[active]
                if f<=0:
                    continue
                count += 1
                if best is None or f>best['f']:
                    best = dict(bg=1-f, f=f, beta=beta, th=th, tc=tc, active=active,
                                ch=f*ch, cc=f*cc, muh=muh, muc=muc, dh=dh, dc=dc)
    row = dict(id=ID,origin=source['origin'],mode=lag['mode'],margin=margin,n=count)
    if best:
        row.update(best)
    return row


def main():
    sources = records('dust-radii-source')
    lags = [r for r in records('dust-radii') if r['id']==ID]
    assert len(sources)==4 and all(r['id']==ID for r in sources) and len(lags)==3
    rows = [solve(s,t,m) for s in sources for t in lags for m in (0.,.05)]
    with (DATA/'dust-fraction.csv').open('w',newline='',encoding='utf-8') as stream:
        writer = DictWriter(stream,fieldnames=max(rows,key=len).keys(),lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)
    for r in rows:
        print(r['origin'], r['mode'], r['margin'], r['n'], r.get('bg'), r.get('active'))


if __name__=='__main__':
    main()
