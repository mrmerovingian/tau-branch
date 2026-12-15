"""Post-hoc resolution of the five failing residuals. No change to the main selection."""
import time,tempfile,subprocess,resource
from run import compile_solver,utc
from analyse import Path,dest,load,np,json,csv,sha,summary,qualify
with (dest/'resolved.csv').open() as stream:
    ids=sorted({int(float(s['id'])) for s in csv.DictReader(stream) if s['flagged']=='True' and s['pass_last_three']=='False'})
assert len(ids)==5
with tempfile.TemporaryDirectory() as where:
    tmp=Path(where)
    opts,h=compile_solver(tmp)
    text=Path('code/stress.cpp').read_text()
    (tmp/'profile.hpp').write_text(text[text.index('struct Profile'):text.index('struct Sample')])
    src=Path('code/refine.cpp').read_text().replace('ids{-1}','ids').replace('128,256,512,1024,1536,2048,3072,4096,6176','8192,11360,16384')
    (tmp/'last.cpp').write_text(src)
    subprocess.run(opts[:-1]+[where+'/last.cpp','-I','code','-o',where+'/last'],check=True)
    t=time.perf_counter()
    cpu=lambda:sum(resource.getrusage(resource.RUSAGE_CHILDREN)[:2])
    start=cpu()
    with (dest/'last.csv').open('wb') as f:
        subprocess.run([where+'/last'],input=(' '.join(str(i) for i in ids)+'\n').encode(),stdout=f,check=True)
    elapsed=time.perf_counter()-t;used=cpu()-start
with (dest/'last.csv').open() as f:
    keys=f.readline().strip().split(',')
    a=np.loadtxt(f,delimiter=',')
assert (a[::3,0]==ids).all() and np.isfinite(a).all()
series=[load(a[i::3],keys) for i in range(3)]
keep,gates=qualify(series)
data=dict(ids=ids,wall=elapsed,cpu=used,date=utc(),gates=gates,sha=sha((dest/'last.csv').read_bytes()),
          code=sha(Path('code/last.py').read_bytes()),worst_cu=float(series[-1]['cu'].max()),
          grids=[summary(s,np.ones(len(ids),dtype=bool)) for s in series])
(dest/'last.json').write_text(json.dumps(data,indent=2)+'\n')
print(data)
