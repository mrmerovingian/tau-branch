"""Flux-weighted wavelengths and within-run bounds for continuous spectral tilt."""
import csv
from decimal import Decimal as D, Inexact, localcontext
from fractions import Fraction as Q
from math import floor, log, log1p, tanh
if __package__:
    from . import calibration, continuum, tilt
else:
    import calibration, continuum, tilt

DATA = calibration.DATA
MASKS = {m:continuum.windows(*continuum.CASES[m]) for m in calibration.FOCUS}


def mean_wavelengths():
    knots = sorted({x for sets in MASKS.values() for b in sets for interval in b for x in interval})
    with localcontext() as ctx:
        ctx.prec = 170
        ctx.traps[Inexact] = True
        for row,h,y in continuum.selected():
            idx = int(row['idx'])
            step = D(h['CDELT1'])
            x = D(h['CRVAL1']) + (D('0.5')-D(h['CRPIX1']))*step
            i, mass, moment, sums = 0, D(0), D(0), {}
            for stop in knots:
                while x + step <= stop:
                    if x+step>knots[0]:
                        assert y[i] >= 0
                    m = D.from_float(y[i])*step
                    mass += m
                    moment += m*(x+step/2)
                    x += step
                    i += 1
                assert y[i]>=0 and x<=stop<x+step
                m = D.from_float(y[i])*(stop-x)
                sums[stop] = mass+m, moment+m*(x+stop)/2
            for mask, bands in MASKS.items():
                values = []
                for parts in bands:
                    total, first = (sum(sums[r][j]-sums[l][j] for l,r in parts) for j in range(2))
                    values.append(Q(first)/Q(total))
                yield mask,idx,values


def search(mask,key,ids,means,intensity):
    edges = MASKS[mask]
    centre, delta, radius = [], [], []
    for b,windows in enumerate(edges):
        values = [means[mask,i][b] for i in ids]
        x = round((min(values)+max(values))/2,3)
        centre.append(float(x))
        delta.append(float(max(abs(x-u) for u in values)))
        radius.append((windows[-1][1]-windows[0][0])/2)
    weights = [(centre[k]-centre[j])/(centre[k]-centre[i]) for i,j,k in tilt.PROJECTIONS]
    curves = {n:[w*intensity[mask,n][i]+(1-w)*intensity[mask,n][k]-intensity[mask,n][j]
                 for w,(i,j,k) in zip(weights,tilt.PROJECTIONS)] for n in ids}
    for drift in (5,10,20):
        b = log1p(drift/100)/2000
        costs = [2*b*d+(b*r)**2/2 for r,d in zip(radius,delta)]
        penalty = [w*costs[i]+costs[j]+(1-w)*costs[k] for w,(i,j,k) in zip(weights,tilt.PROJECTIONS)]
        result = tilt.refine(curves,penalty,tilt.best(curves,ids,penalty))
        bound = floor(1e8*tanh(min(row[-1] for row in result)/4))/1e6 if result else 0
        triple = ' '.join(str(r[0]) for r in result) if bound else ''
        bands = ' '.join(r[3] for r in result) if bound else ''
        yield mask,key,drift,bound,triple,bands


def main():
    groups = calibration.samples()
    means = {(m,i):values for m,i,values in mean_wavelengths()}
    with (DATA/'continuum.csv').open() as f:
        flux = {(r['mask'],int(r['idx'])):[log(float(r['I'+str(b)])) for b in range(1,6)]
                for r in csv.DictReader(f)}
    with (DATA/'wavelength.csv').open('w',newline='') as f:
        w = csv.writer(f,lineterminator='\n')
        w.writerow('mask idx x1 x2 x3 x4 x5'.split())
        for (m,i),values in sorted(means.items()):
            w.writerow([m,i,*values])
    with (DATA/'moments.csv').open('w',newline='') as f:
        w = csv.writer(f,lineterminator='\n')
        w.writerow('mask sample drift lower epochs bands'.split())
        for mask in MASKS:
            for key,ids in groups.items():
                w.writerows(search(mask,key,ids,means,flux))


if __name__=='__main__':
    main()
