"""Positive rank-two witnesses for simultaneous fits to all five intensity bands.
Floating-point search. Only the exported decimal factors enter the exact test.
"""
from itertools import combinations
import csv
if __package__:
    from .colours import samples,hull,ROOT
else:
    from colours import samples,hull,ROOT


def fit(points):
    """Fit two nonnegative coefficients for fixed templates in relative L-infinity."""
    v=hull(points)
    candidates=[0.,1.]
    for (x,y),(a,b) in zip(v,v[1:]+v[:1]):
        if x-a!=y-b:
            t=(x-a)/(x-a-y+b)
            if 0<t<1:
                candidates.append(t)
    def trial(t):
        y=[a*(1-t)+t*b for a,b in v]
        m,M=min(y),max(y)
        return (M-m)/(M+m),2*(1-t)/(M+m),2*t/(M+m)
    return min(map(trial,candidates))


def optimise(rows):
    ids=list(rows)
    values=[[float(x) for x in rows[i].values()] for i in ids]
    best=None
    for a,b in combinations(range(5),2):
        anchor=[(v[a],v[b]) for v in values]
        for n in range(24):
            templates=[fit([(x/v[j],y/v[j]) for (x,y),v in zip(anchor,values)])[1:]
                       for j in range(5)]
            weights=[fit([(x/q,y/q) for (x,y),q in zip(templates,row)]) for row in values]
            error=max(t[0] for t in weights)
            anchor=[t[1:] for t in weights]
            if best is None or error<best[0]:
                best=error,templates,list(zip(ids,anchor))
    return best


if __name__=='__main__':
    with (ROOT/'data/mixture.csv').open('w',newline='') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(('sample','kind','idx','first','second'))
        for key,rows in samples():
            err,spectra,coeff=optimise(rows)
            print(key,len(rows),100*err)
            for j,(a,b) in enumerate(spectra,1):
                w.writerow((key,'band',j,a,b))
            for i,(a,b) in coeff:
                w.writerow((key,'epoch',i,a,b))
