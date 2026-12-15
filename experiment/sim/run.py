"""Launch from experiment/. C++17 plus stdlib. Output order is independent of scheduling."""
from pathlib import Path
import datetime as dt
import hashlib,json,gzip,platform,resource,subprocess,sys,time,os,shutil

root=Path(__file__).resolve().parent.parent
os.chdir(root)
mode=sys.argv[1]
if mode not in ('pilot','main','refine'): raise SystemExit('Expected pilot/main/refine')
tmp=root.parent/'tmp'/'run079'
tmp.mkdir(parents=True,exist_ok=True)
out=root/'results'
out.mkdir(exist_ok=True)
exe=tmp/'evolve'
flags=['clang++','-std=c++17','-O3','-Wall','-Wextra','-ffp-contract=off','sim/evolve.cpp']
subprocess.run(flags+['-o',str(exe)],check=True)
def hashfile(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def utc():
    return dt.datetime.now(dt.timezone.utc).isoformat(timespec='seconds')
meta={'mode':mode,'start':utc(),'arch':platform.machine(),'system':platform.system(),
      'cores':os.cpu_count(),'python':platform.python_version(),'flags':flags,
      'compiler':subprocess.check_output(['clang++','--version'],text=True).splitlines()[0],
      'sources':{p:hashfile(p) for p in ['sim/evolve.cpp','sim/run.py','sim/controls.txt','protocol.md']},
      'runs':[]}
def record(name,n,jobs,seed,cases,trace=None):
    path=tmp/(name+'.csv')
    params=[str(exe),str(n),str(jobs),str(seed),str(cases),str(path)]
    if trace:params.append(str(out/trace))
    cpu=lambda:sum(resource.getrusage(resource.RUSAGE_CHILDREN)[:2])
    c=cpu();t=time.perf_counter()
    subprocess.run(params,check=True)
    elapsed=time.perf_counter()-t;used=cpu()-c
    if isinstance(cases,int) or mode=='refine' and not trace:
        dest=out/(name+'.csv.gz')
        with path.open('rb') as f,dest.open('wb') as raw,gzip.GzipFile(filename='',mode='wb',fileobj=raw,mtime=0,compresslevel=5) as dst:
            shutil.copyfileobj(f,dst)
    else:
        dest=out/(name+'.csv')
        shutil.copyfile(path,dest)
    info=dict(name=name,N=n,threads=jobs,seed=seed,inputs=cases,seconds=round(elapsed,5),
              cpu_seconds=round(used,4),file=dest.name,sha256=hashfile(dest),csv_sha256=hashfile(path))
    if trace:info.update(trace=trace,trace_sha256=hashfile(out/trace))
    meta['runs'].append(info)
    print(name,elapsed,used,flush=True)
    meta['end']=utc()
    (out/(mode+'.json')).write_text(json.dumps(meta,indent=2)+'\n')
jobs=min(10,os.cpu_count() or 1)
if mode=='pilot':
    for n in (32,64,128,256):
        record('control'+str(n),n,1,41,'@sim/controls.txt')
    for n in (64,128):
        record('pilot'+str(n),n,1,20261214,512)
elif mode=='main':
    for n in (64,128,256):
        record('main'+str(n),n,jobs,20261215,100000)
else:
    for n in (512,1024,2048):
        record('refine'+str(n),n,jobs,20261215,'@results/refine.ids')
    record('hero',2048,1,20261215,'@results/hero.ids','probe.csv')
