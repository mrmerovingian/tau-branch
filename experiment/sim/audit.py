"""Overlap of the primary sample with diagnostic runs. Run after cross.py."""
from score import np,calc,read,compare,out,json,Path,hashlib
tmp=Path('../tmp/run079')
r=[calc(read('main',n)) for n in (64,128,256)]
keep,_=compare(*r)
f=tmp/'cross512-2.csv'
assert hashlib.sha256(f.read_bytes()).hexdigest()==json.loads((out/'cross.json').read_text())['runs'][0]['csv_hash']
with f.open() as stream:
    a=calc(dict(zip(stream.readline().strip().split(','),np.loadtxt(stream,delimiter=',').T)))
s=keep&a['signs']
d={'accepted':int(keep.sum()),'matching':int(s.sum()),'lost':np.where(keep&~s)[0].tolist()}
for name in ['G','x','b','gap','balance','strong','cu','cv']:
    v=abs(a[name][s]-r[-1][name][s])
    d[name]=dict(median_difference=float(np.median(v)),max_difference=float(v.max()),
                 min_fine=float(a[name][s].min()),max_fine=float(a[name][s].max()))
d['changed']=list(map(int,np.where(r[-1]['signs']!=a['signs'])[0]))
d['max_relative_G_change']=float(np.max(abs(a['G'][s]-r[-1]['G'][s])/(1+a['G'][s])))
(out/'overlap.json').write_text(json.dumps(d,indent=2)+'\n')
print(d)
(out/'changed.ids').write_text(''.join(str(v)+'\n' for v in d['changed']))
