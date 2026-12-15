"""Simultaneous TESS contrasts for 3C 273 and nearby controls.
The statistic scans one phase shared by two sectors. All comparisons use
the target's time coordinate for a given exposure. No Gaussian errors assumed.
"""
from decimal import Decimal
import numpy as np
if __package__:
    from .controls_sources import bundle,target
    from .aperture import PHASES,templates,DAY
    from .tess import store
else:
    from controls_sources import bundle,target
    from aperture import PHASES,templates,DAY
    from tess import store

SECTORS=(46,91)
GROUPS=('fixed','all','raw')
HOURS=(0,6,12,18)
AMPS=(.0005,.001,.002,.003,.005,.01)


def photometry():
    stars,rows=bundle()
    measurements=target()
    array=np.full((len(measurements),len(stars)),np.nan)
    for row in rows:
        j=int(row['j'])
        assert row['q']==measurements[j]['quality']
        if row['q']=='0':
            array[j,int(row['idx'])]=float(row['flux'])
    fixed=np.array([int(r['idx']) for r in stars if min(int(r[k]) for k in ('n46','n91'))>0])
    assert len(fixed)==6 and fixed[0]==0
    frames={}
    for s in SECTORS:
        use=[i for i,r in enumerate(measurements) if int(r['sector'])==s and r['quality']=='0']
        t=np.array([float((Decimal(measurements[i]['hjd'])-2458000)*DAY) for i in use])
        assert np.all(np.diff(t)>0)
        f=array[use]
        pool=np.where(np.isfinite(f).all(axis=0))[0]
        assert np.nanmin(f)>0 and np.isnan(f[:,list(set(range(len(stars)))-set(pool))]).all()
        y=np.log(f)
        y[:,pool]-=np.median(y[:,pool],axis=0)
        res={}
        for group,indices in [('fixed',fixed),('all',pool)]:
            res[group]=np.stack([y[:,i]-np.median(y[:,indices[indices!=i]],axis=1)
                                 for i in fixed],axis=1)
        res['raw']=y[:,fixed]
        frames[s]=t,templates(t,s),res
    return fixed,frames


def design(t,T,hour,degree):
    # P T after blockwise projection. The same regression removes offsets from
    # the log flux. By self-adjointness PT is sufficient for the inner product.
    PT=T.copy()
    cut=np.where(np.diff(np.floor((t-3600*hour)/DAY))!=0)[0]+1
    for ix in np.split(np.arange(t.size),cut):
        PT[ix]-=PT[ix].mean(axis=0)
        if degree and len(ix)>1:
            v=t[ix]-np.mean(t[ix])
            PT[ix]-=np.outer(v,(v@PT[ix])/(v@v))
    norm=(PT*PT).sum(axis=0)
    assert np.min(norm)>1
    return PT.T/norm[:,None]


def scores(fixed,frames):
    for hour in HOURS:
        for degree in (0,1):
            coeff={}
            injection={}
            for s in SECTORS:
                t,T,y=frames[s]
                P=design(t,T,hour,degree)
                for group in GROUPS:
                    coeff[s,group]=P@y[group]
                if hour==0:
                    # log flux receives log(1+a*on_fraction). The comparison
                    # stars used for target reduction do not include the target.
                    for a in AMPS:
                        injection[s,a]=P@np.log1p(a*T)
            for group in GROUPS:
                b,c=[coeff[s,group] for s in SECTORS]
                Q=np.minimum(b,c)
                best=Q.argmax(axis=0)
                maxima=Q.max(axis=0)
                threshold=max(maxima[1:])
                for j,q in enumerate(fixed):
                    i=best[j]
                    yield 'summary',(group,hour,degree,q,i,b[i,j],c[i,j],maxima[j],
                                    1+np.count_nonzero(maxima>maxima[j]),threshold)
                for i in range(288):
                    yield 'phase',(group,hour,degree,i,b[i,0],c[i,0],Q[i,1:].max())
                if hour==0:
                    for a in AMPS:
                        J=np.minimum(b[:,0,None]+injection[46,a],c[:,0,None]+injection[91,a])
                        fit=J.max(axis=0)
                        dt=(PHASES[J.argmax(axis=0)]-PHASES+DAY/2)%DAY-DAY/2
                        ok=(fit>threshold)&(abs(dt)<=600)&(np.abs(np.expm1(fit)-a)<=.2*a)
                        yield 'test',(group,degree,a,threshold,np.sum(fit>threshold),np.sum(ok),
                                     np.median(np.expm1(fit)),np.median(abs(dt)))


def main():
    rows={'summary':[],'phase':[],'test':[]}
    for kind,row in scores(*photometry()):
        rows[kind].append(row)
    store('controls','group hour degree idx i b46 b91 score rank threshold',rows['summary'])
    store('controls-phase','group hour degree i b46 b91 max_other',rows['phase'])
    store('controls-test','group degree amplitude threshold above recovered median_fit median_delay',rows['test'])
    for g in GROUPS:
        for d in (0,1):
            r=[q for q in rows['summary'] if q[0]==g and q[2]==d and q[3]==0]
            s=r[0]
            print(g,d,'phase',s[4],'fit46,91,score %,controls %',
                  np.round(100*np.expm1([*s[5:8],s[-1]]),4),'ranks',[int(v[8]) for v in r],
                  'recovery',[int(q[5]) for q in rows['test'] if q[:2]==(g,d)])


if __name__=='__main__':
    main()
