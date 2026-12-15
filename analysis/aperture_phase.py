"""Transfer a phase between TESS sectors without refitting it on the target.
Repeat after sliding the offset-removal window and removing local slopes.
"""
import csv
import numpy as np
if __package__:
    from .aperture import DATA, DAY, RULES, RADII, frames, templates, aperture, gaussian, store
else:
    from aperture import DATA, DAY, RULES, RADII, frames, templates, aperture, gaussian, store


def summaries(rows,s):
    times,pix,x,y=frames(rows,s)
    weights=np.array([aperture(x,y,r) for r in RADII])
    flux=pix@weights.T
    gain=weights@gaussian(x,y,2.)
    Y=flux/(np.median(flux[:,1])*gain)
    T=templates(times,s)
    raw_t2=(T*T).sum(axis=0)
    raw_ty=T.T@Y
    for h in range(24):
        cut=np.where(np.diff(np.floor((times-3600*h)/DAY))!=0)[0]+1
        # Apply the same orthogonal projection to data and templates.
        dots=[raw_ty.copy(),raw_ty.copy()]
        norms=[raw_t2.copy(),raw_t2.copy()]
        for indices in np.split(np.arange(len(times)),cut):
            tx=T[indices]
            v=times[indices]-np.mean(times[indices])
            for degree,axis in enumerate([np.ones(len(v)),v]):
                if not np.any(axis):
                    continue
                axis=axis/np.linalg.norm(axis)
                q=axis@tx
                for j in range(degree,2):
                    dots[j]-=np.outer(q,axis@Y[indices])
                    norms[j]-=q*q
        for j in range(2):
            assert min(norms[j])>0
            for k,r in enumerate(RADII):
                yield (r,j,h),int(np.argmax(dots[j][:,k]/np.sqrt(norms[j]))),dots[j][:,k]/norms[j]


def table(rows):
    stats=[{key:(i,a) for key,i,a in summaries(rows,s)} for s in RULES]
    for (r,j,h),(i,a) in stats[0].items():
        k,b=stats[1][r,j,h]
        yield r,j,h,i,a[i],b[i],k,b[k],a[k]


if __name__=='__main__':
    with (DATA/'tess-pixels.csv').open() as f:
        data=list(table(list(csv.DictReader(f))))
    store('aperture-phase','radius degree hour i46 fit46 to91 i91 fit91 to46',data)
    for r in RADII:
        for j in (0,1):
            sample=[q for q in data if q[:2]==(r,j)]
            print(r,j,sample[0][3:],*[sum(v[k]>0 for v in sample) for k in [5,8]],
                  'both',sum(v[5]>0 and v[8]>0 for v in sample))
