"""Alternative cap via the phase angle theta + cot(theta) = H*omega. No score imports."""
import hashlib,io,json,gzip,zipfile,os,sys,math
from pathlib import Path
import numpy as np
root=Path(__file__).resolve().parents[1]
os.chdir(root)
out=Path('reports')
archive=root.parents[1]/'stress-data.zip'
log=json.loads((out/'run.json').read_text())
def load(raw):
    stream=io.BytesIO(raw)
    names=stream.readline().decode().strip().split(',')
    return dict(zip(names,np.loadtxt(stream,delimiter=',',ndmin=2).T))
def block(b):
    if Path('raw',b['file']).is_file():
        raw=Path('raw',b['file']).read_bytes()
    else:
        with zipfile.ZipFile(archive) as z:raw=z.read('raw/'+b['file'])
    data=gzip.decompress(raw)
    assert hashlib.sha256(data).hexdigest()==b['csv_sha256']
    return load(data)
def sign(a):return (a['ok']==1)&(a['ru']<0)&(a['K0']>0)&(a['K1']<0)
def filter_all(v):
    b,c=v[-2:]
    select=np.logical_and.reduce([sign(t) for t in v])
    quality=(c['cu']<.002)&(c['cv']<.002)&(c['balance']<.001)&(abs(c['G']-c['Ggeom'])<.02*(1+c['G']))
    stable=(np.maximum(abs(b['x']-c['x']),abs(b['b']-c['b']))<.001)&(abs(b['G']-c['G'])<.02*(1+c['G']))
    margin=np.logical_and.reduce([np.abs(c[key]-b[key])<.5*np.abs(c[key]) for key in ['K0','K1','ru']])
    return select&quality&stable&margin
def integral(a):
    om=np.sqrt(a['G']/2)
    # Stops have no measured ray. Exclude before evaluating its envelope.
    H=1/(1-np.where(a['ok']>0,a['x'],.5))
    # For H*omega < pi/2 the required tangency lies beyond the segment.
    lo=np.zeros_like(om);hi=np.full_like(om,np.pi/2)
    for j in range(58):
        theta=(lo+hi)/2
        late=theta+1/np.tan(theta)>H*om
        lo=np.where(late,theta,lo)
        hi=np.where(late,hi,theta)
    theta=np.minimum((lo+hi)/2,om)
    cut=np.divide(theta,om,where=om!=0,out=np.ones_like(om))
    left=cut*(1+np.sinc(2*theta/np.pi))/2
    right=(np.cos(theta)/(H-cut))**2*((H-cut)**3-(H-1)**3)/3
    assert np.isfinite(left+right).all()
    return np.where(a['ok']>0,left+right,np.nan)
data=[block(b) for b in log['runs']]
a={k:np.concatenate([b[k] for b in data]) for k in data[0]}
assert np.isfinite(np.array(list(a.values()))).all()
s=sign(a)
v=integral(a)*a['b']**2
violations=s&(v>=1)
strong=s&(v>=a['J'])
assert not np.any(s&(a['J']>=1))
counts=[int(np.sum(violations[i::4])) for i in range(4)]
strong_counts=[int(np.sum(strong[i::4])) for i in range(4)]
flags=set(map(int,a['id'][strong|violations]))
assert counts==[10,1,0,0] and strong_counts==[71,19,3,0] and len(flags)==90
group=[{k:r[i::4] for k,r in a.items()} for i in range(4)]
passed=filter_all(group)
assert passed.sum()==42147
assert not ((violations|strong)[3::4]&passed).any()
assert int(a['id'][3::4][passed][np.argmin((integral(group[-1])**(-.5)-group[-1]['b'])[passed])])==52098
old=Path('../results')
m=[load(gzip.decompress((old/f'{name}.csv.gz').read_bytes())) for name in ('main64','main128','main256','cross512')]
original=filter_all(m[:3])&sign(m[3])
stricter=original&filter_all(m[1:])
assert original.sum()==35857 and stricter.sum()==35856
assert np.where(original&~stricter)[0].tolist()==[81837]
print('Rows',len(s),'R2',counts,'integral',strong_counts,'flagged',len(flags),'retained',int(passed.sum()))
print('Distinct R2 IDs',len(set(map(int,a['id'][violations]))))
print('Retained in 0.79',int(original.sum()),'after all filters on three last grids',int(stricter.sum()),'exception 81837')
