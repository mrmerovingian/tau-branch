"""No project score code required. Run with NumPy from audit root."""
import numpy as np
from pathlib import Path
from io import BytesIO
import os,hashlib,csv,json,gzip,sys
os.chdir(Path(__file__).resolve().parents[1])
folder=Path(sys.argv[1]) if len(sys.argv)>1 else Path('raw')
dest=Path(sys.argv[2]) if len(sys.argv)>2 else Path('reports')
dest.mkdir(parents=True,exist_ok=True)
def sha(d):return hashlib.sha256(d).hexdigest()
def cap(x,g):
    # Solve omega*tan(omega*z)=d/(1-d*z) up to the first cosine zero.
    o=np.sqrt(np.maximum(g/2,1.e-40));d=1-x
    a=np.zeros_like(g);b=np.minimum(1,np.pi/(2*o))
    for _ in range(52):
        z=.5*(a+b)
        side=(1-d*z)*o*np.tan(o*z)<d
        a=np.where(side,z,a)
        b=np.where(side,b,z)
    z=(a+b)/2
    y=np.cos(o*z);p=-o*np.sin(o*z);w=1-z
    I=z/2+np.sin(2*o*z)/(4*o)+w*(y*y+w*p*(y+w*p/3))
    return 1/np.sqrt(I)
def load(rows,keys):
    a={k:v for k,v in zip(keys,rows.T)}
    a['signs']=(a['ok']>0)&(a['K0']>0)&(a['K1']<0)&(a['ru']<0)
    a['bound']=cap(a['x'],a['G'])
    a['gap']=a['bound']-a['b']
    a['strong']=a['J']-(a['b']/a['bound'])**2
    a['deltaG']=abs(a['G']-a['Ggeom'])/(1+a['G'])
    a['quality']=(np.maximum(a['cu'],a['cv'])<.002)&(a['balance']<.001)&(a['deltaG']<.02)
    a['failedR2']=a['signs']&(a['gap']<=0)
    a['failedJ']=a['signs']&(a['strong']<=0)
    a['failedR1']=a['signs']&(a['J']>=1)
    return a
def data():
    meta=json.loads((folder/'log.json').read_text())
    for k,h in meta['hashes'].items():assert sha(Path(k).read_bytes())==h,k
    allrows=[]
    for run in meta['runs']:
        d=gzip.decompress((folder/run['file']).read_bytes())
        assert sha(d)==run['csv_sha256']
        stream=BytesIO(d)
        keys=stream.readline().decode().strip().split(',')
        a=np.loadtxt(stream,delimiter=',')
        assert np.isfinite(a).all()
        allrows.append(a)
    t=np.vstack(allrows)
    assert np.array_equal(t[:,0],np.arange(len(t))//4)
    series=[load(t[j::4],keys) for j in range(4)]
    assert all((r['N']==128<<j).all() for j,r in enumerate(series))
    return series,meta
def qualify(series):
    p,r=series[-2:]
    stable=np.logical_and.reduce([a['signs'] for a in series])
    quality=stable&r['quality']
    conv=quality&(abs(r['x']-p['x'])<.001)&(abs(r['b']-p['b'])<.001)&(abs(r['G']-p['G'])<.02*(1+r['G']))
    keep=conv.copy()
    for k in ('K0','K1','ru'):keep&=abs(r[k])>2*abs(r[k]-p[k])
    return keep,[int(x.sum()) for x in (stable,quality,conv,keep)]
def summary(a,mask):
    s=a['signs']&mask
    result=dict(inputs=int(mask.sum()),stops=int((mask&(a['ok']==0)).sum()),signs=int(s.sum()))
    for k in ('failedR1','failedR2','failedJ'):result[k]=int((a[k]&mask).sum())
    if s.any():
        for k in ('gap','strong'):
            i=int(np.argmin(np.where(s,a[k],np.inf)))
            result[k]=dict(minimum=float(a[k][i]),id=int(a['id'][i]))
    return result
def main():
    series,meta=data()
    r=series[-1];n=len(r['id']);mask=np.ones(n,dtype=bool)
    keep,gates=qualify(series)
    s=dict(cases=n,seconds=meta['solver_seconds'],cpu_seconds=sum(b['cpu'] for b in meta['runs']),
           blocks=len(meta['runs']),grids=[summary(a,mask) for a in series],gates=gates,final=summary(r,keep))
    for k in ('kind','probe8','start8'):
        s[k]={int(i):summary(r,keep&(r[k]==i)) for i in np.unique(r[k])}
    s['ranges']={k:[float(fn(r[k][keep])) for fn in [np.min,np.median,np.max]] for k in ('x','G','b','gap','deltaG','balance')}
    s['above1']=int((keep&(r['b']>1)).sum())
    s['sign_issue']=int((keep&(r['b']>=1)&(r['s0']<=0)).sum())
    s['attempted_cells']=int(n*sum((128<<j)**2//2 for j in range(4)))
    s['adjusted_input']=int((r['adjust']>0).sum())
    raw=np.logical_or.reduce([a[k] for a in series for k in ('failedR1','failedR2','failedJ')])
    s['flagged_unique']=int(raw.sum());s['flagged_and_kept']=int((raw&keep).sum())
    s['flagged_finest']=int((r['failedR1']|r['failedR2']|r['failedJ']).sum())
    with (dest/'flags.csv').open('w') as stream:
        w=csv.writer(stream);keys='id N kind x G b bound gap J strong K0 K1 ru deltaG balance failedR1 failedR2 failedJ'.split()
        w.writerow(keys+['retained'])
        for i in np.flatnonzero(raw):
            for a in series:w.writerow([a[k][i] for k in keys]+[keep[i]])
    with (dest/'blocks.csv').open('w') as stream:
        w=csv.writer(stream);w.writerow(['first','inputs','kept','violations_R2','min_gap','min_strong','wall_s'])
        for t in meta['runs']:
            b=keep&(r['id']>=t['first'])&(r['id']<t['first']+t['count'])
            w.writerow([t['first'],t['count'],int(b.sum()),int(r['failedR2'][b].sum()),r['gap'][b].min(),r['strong'][b].min(),t['wall']])
    (dest/'result.json').write_text(json.dumps(s,indent=2)+'\n')
    print({k:v for k,v in s.items() if k not in ('kind','probe8','start8','ranges')})
if __name__=='__main__':main()
