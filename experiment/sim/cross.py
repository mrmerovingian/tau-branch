"""Additional sensitivity checks after the main experiment, same initial configurations."""
from score import out, calc, read, cases, np, json, hashlib, Path
import subprocess,time,resource
tmp=Path('../tmp/run079')
tmp.mkdir(exist_ok=True,parents=True)
flags=['clang++','-std=c++17','-O3','-ffp-contract=off']
p=tmp/'cross'
subprocess.run(flags+['sim/cross.cpp','-o',str(p)],check=True)
main=calc(read('main',256))
def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()
meta={'threads':10,'seed':20261215,'flags':flags,'hashes':{k:digest('sim/'+k) for k in ('cross.py','cross.cpp','evolve.cpp','differences.hpp','score.py','target.cpp')},'runs':[]}
for n,k in [(512,2),(256,1),(256,3)]:
    csv=tmp/f'cross{n}-{k}.csv'
    cpu=lambda:sum(resource.getrusage(resource.RUSAGE_CHILDREN)[:2])
    start=time.perf_counter();used=cpu()
    with csv.open('w') as stream:
        subprocess.run([str(p),str(n),str(k),'100000'],stdout=stream,check=True)
    t=time.perf_counter()-start;used=cpu()-used
    r=calc(dict(zip(csv.open().readline().strip().split(','),np.loadtxt(csv,delimiter=',',skiprows=1).T)))
    assert np.array_equal(r['id'],main['id'])
    overlap=r['signs']&main['signs']
    sample=r['signs']
    report=dict(N=n,initial_u=k/2,wall_seconds=t,cpu_seconds=used,csv_hash=digest(csv),**cases(r),
                shared_signs=int(overlap.sum()),different_signs=int((main['signs']!=sample).sum()),
                changed_stop=int((main['ok']!=r['ok']).sum()))
    if sample.any():
        report['x_range']=[float(r['x'][sample].min()),float(r['x'][sample].max())]
        report['closest_id']=int(np.argmin(np.where(sample,r['gap'],np.inf)))
    if k==2:
        report['changes']={key:[float(fn(abs(r[key][overlap]-main[key][overlap]))) for fn in (np.median,np.max)] for key in ('b','G','x','gap')}
        report['sign_disagreements']=np.flatnonzero(main['signs']!=sample).tolist()
    meta['runs'].append(report)
    (out/'cross.json').write_text(json.dumps(meta,indent=2)+'\n')
    print(report,flush=True)
