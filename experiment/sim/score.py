"""Compare AFTER running the double-null evolution. Requires NumPy."""
import os,csv,json,hashlib,sys,math
from pathlib import Path
import numpy as np
os.chdir(Path(__file__).resolve().parents[1])
out=Path('results')
def read(mode,n):
    rec=next(r for r in json.loads((out/(mode+'.json')).read_text())['runs'] if r['name']==mode+str(n))
    f=out/rec['file']
    assert hashlib.sha256(f.read_bytes()).hexdigest()==rec['sha256']
    a=np.loadtxt(f,delimiter=',',skiprows=1,ndmin=2)
    assert np.isfinite(a).all()
    keys='id ok b x G J K0 K1 ru cu cv balance Ggeom minr dr dh df scatter'.split()
    assert len(keys)==a.shape[1]
    return dict(zip(keys,a.T))
def bound(x,g):
    d=1-x
    om=np.sqrt(np.maximum(g/2,1.e-28))
    lo=np.zeros_like(x)
    hi=np.minimum(1,np.pi/(2*om))
    for _ in range(51):
        s=.5*(lo+hi);q=d*np.cos(om*s)-om*(1-d*s)*np.sin(om*s)
        lo=np.where(q>0,s,lo);hi=np.where(q>0,hi,s)
    z=(lo+hi)/2
    w=1-d*z
    I=z/2+np.sin(2*om*z)/(4*om)+(np.cos(om*z)/w)**2*(1-z)*(w*w+w*x+x*x)/3
    return 1/np.sqrt(I)
def calc(a):
    a['ok']=a['ok']>0
    a['signs']=a['ok']&(a['K0']>0)&(a['K1']<0)&(a['ru']<0)
    a['cap']=bound(a['x'],a['G'])
    a['gap']=a['cap']-a['b']
    a['strong']=a['J']-(a['b']/a['cap'])**2
    a['diffG']=abs(a['G']-a['Ggeom'])/(1+a['G'])
    return a
def cases(a):
    flag=a['signs']
    s=a['ok'].copy(); dropped={}
    for k,test in [('initial',a['K0']>0),('transverse',a['K1']<0),('incoming',a['ru']<0)]:
        dropped[k]=int((s&~test).sum());s&=test
    assert np.array_equal(flag,s)
    pack=dict(total=len(flag),stopped=int((~a['ok']).sum()),rejected=dropped,signs=int(flag.sum()))
    for k in ['gap','strong']:
        pack[k+'_nonpositive']=int(((a[k]<=0)&flag).sum())
        if flag.any():pack['min_'+k]=float(a[k][flag].min())
    return pack
def row(a,i):
    return {k:float(a[k][i]) for k in 'id x G b cap gap J strong K0 K1 ru cu cv balance Ggeom scatter'.split()}
def compare(a,b,c):
    for q in (a,b):assert np.array_equal(q['id'],c['id'])
    stable=a['signs']&b['signs']&c['signs']
    quality=stable&(c['cu']<.002)&(c['cv']<.002)&(c['balance']<.001)&(c['diffG']<.02)
    conv=quality&(abs(c['x']-b['x'])<.001)&(abs(c['b']-b['b'])<.001)&(abs(c['G']-b['G'])<.02*(1+c['G']))
    good=conv.copy()
    for k in ('K0','K1','ru'):good&=abs(c[k])>2*abs(c[k]-b[k])
    return good,[int(t.sum()) for t in (stable,quality,conv,good)]
def main():
    assert abs(bound(.5,2.)-1.16624192604733)<2e-14
    summary={'numpy':np.__version__,'pilot':{str(n):cases(calc(read('pilot',n))) for n in (64,128)}}
    grid=(64,128,256)
    aa=[calc(read('main',n)) for n in grid]
    a,b,c=aa
    assert np.array_equal(c['id'],np.arange(100000))
    good,summary['gates']=compare(*aa)
    summary['main']={str(n):cases(r) for n,r in zip(grid,aa)}
    indices=np.flatnonzero(good)
    def ranking(k,idx):
        return idx[np.argsort(c[k][idx],kind='stable')]
    smallest=ranking('gap',indices)[0]
    summary['near']=row(c,smallest)
    summary['nearStrong']=row(c,ranking('strong',indices)[0])
    summary['xtent']={k:[float(np.min(c[k][good])),float(np.median(c[k][good])),float(np.max(c[k][good]))]
                      for k in ('x','G','b','gap','strong','balance','cu','cv','diffG','scatter')}
    summary['above1']=int((good&(c['b']>1)).sum())
    summary['families']=[]
    refine=set(indices[::199].tolist())
    for k in ('gap','strong'):
        refine.update(ranking(k,indices)[:25].tolist())
    for i in range(4):
        idx=indices[indices%4==i]
        summary['families'].append(dict(total=len(idx),best=row(c,ranking('gap',idx)[0])))
        for k in ('gap','strong'):refine.update(ranking(k,idx)[:12].tolist())
    raw=set()
    for r in aa:
        raw.update(np.flatnonzero(r['signs']&((r['gap']<=0)|(r['strong']<=0))).tolist())
        for k in ('gap','strong'):
            ii=np.flatnonzero(r['signs'])
            refine.update(ii[np.argsort(r[k][ii])[:10]].tolist())
    refine.update(raw)
    summary['flags']=sorted(raw)
    summary['refine_count']=len(refine)
    # Aggregate the complete accepted set with no decimation for the density plot.
    with (out/'bins.csv').open('w') as f:
        f.write('G_start,b_start,count\n')
        counts,xedges,yedges=np.histogram2d(c['G'][good],c['b'][good],bins=[np.arange(0,41.01,.1),np.arange(0,1.511,.01)])
        assert counts.sum()==good.sum()
        for i,j in zip(*np.where(counts)):f.write(f'{xedges[i]:.1f},{yedges[j]:.2f},{int(counts[i,j])}\n')
    if 'refined' not in sys.argv:
        (out/'hero.ids').write_text(str(smallest)+'\n')
        (out/'refine.ids').write_text(''.join(str(i)+'\n' for i in sorted(refine)))
    else:
        fine=[calc(read('refine',n)) for n in (512,1024,2048)]
        ids=np.array(sorted(refine))
        assert np.array_equal(fine[-1]['id'],ids)
        fg,summary['fine_gates']=compare(*fine)
        summary['refined']={str(n):cases(r) for n,r in zip((512,1024,2048),fine)}
        summary['fine_hero']=row(fine[-1],int(np.flatnonzero(ids==smallest)[0]))
        assert int((out/'hero.ids').read_text())==smallest
        summary['fine_good_from_main']=int((fg&good[ids]).sum())
        summary['refine_failures']=ids[good[ids]&~fg].tolist()
        summary['fine_changes']={}
        for k in ['b','G','gap','x']:
            diff=abs(fine[-1][k][fg]-fine[-2][k][fg])
            summary['fine_changes'][k]=[float(np.median(diff)),float(np.max(diff))]
        summary['convergence']=[]
        for n,r,jj in [(64,a,ids),(128,b,ids),(256,c,ids)]+[(n,r,np.arange(len(ids))) for n,r in zip((512,1024,2048),fine)]:
            vals={k:float(np.median(abs(r[k][jj[fg]]))) for k in ['cu','cv','balance','diffG']}
            summary['convergence'].append({'N':n,**vals})
        rawtrace=np.loadtxt(out/'probe.csv',delimiter=',',skiprows=1)
        assert abs(rawtrace[-1,2]-summary['fine_hero']['b'])<1e-10
    print(json.dumps(summary,indent=1))
    (out/('summary.json' if 'refined' in sys.argv else 'screen.json')).write_text(json.dumps(summary,indent=2)+'\n')
if __name__=='__main__':main()
