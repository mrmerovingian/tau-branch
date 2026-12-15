"""Start from audit root. Never overwrite logs of a previous run."""
from pathlib import Path
import time,datetime,gzip,subprocess,resource,json,sys,hashlib,os,platform,tempfile
os.chdir(Path(__file__).resolve().parents[1])
def digest(a): return hashlib.sha256(a).hexdigest()
def utc():return datetime.datetime.now(datetime.timezone.utc).isoformat(timespec='seconds')
def cpu():return sum(resource.getrusage(resource.RUSAGE_CHILDREN)[:2])
def compile_solver(tmp):
    s=Path("code/differences.hpp").read_text()
    for old,new in [("increments(Data","evolution(Profile"),("probe=3*nv/4","probe=d.probe8*nv/8"),("o.G=max(","if(i==start)obs={L*g.r/c,ray[i].r}; o.G=max(")]:
        assert s.count(old)==1
        s=s.replace(old,new)
    (tmp/'instrumented.hpp').write_text(s)
    cmd=["clang++","-std=c++17","-O3","-ffp-contract=off","-Wall","-Wextra","code/stress.cpp"]
    subprocess.run(cmd+['-I',str(tmp),'-o',str(tmp/'stress')],check=True)
    return cmd,digest(s.encode())
def main(tmp):
    folder=Path(sys.argv[1] if len(sys.argv)>1 else "replay")
    folder.mkdir(exist_ok=True)
    if any(folder.iterdir()):raise SystemExit('Select an empty output folder')
    cmd,h=compile_solver(tmp)
    logs=dict(flags=cmd,header=h,arch=platform.machine(),threads=10,python=platform.python_version(),
        compiler=subprocess.check_output(['clang++','--version'],text=True).splitlines()[0],
        hashes={p:digest(Path(p).read_bytes()) for p in ['code/run.py','code/stress.cpp','code/evolve.cpp','code/differences.hpp','protocol.md']},start=utc(),runs=[])
    used=0
    for i in range(int(sys.argv[2]) if len(sys.argv)>2 else 16):
        c=cpu();t=time.perf_counter()
        b=subprocess.check_output([str(tmp/'stress'),str(8192*i),'8192','128'])
        elapsed=time.perf_counter()-t;seconds=cpu()-c;used+=elapsed
        assert b.count(b'\n')==32769
        dest=folder/f"block{i:02}.csv.gz"
        dest.write_bytes(gzip.compress(b,compresslevel=4,mtime=0))
        rec=dict(file=dest.name,first=8192*i,count=8192,wall=elapsed,cpu=seconds,csv_sha256=digest(b))
        logs['runs'].append(rec)
        logs.update(solver_seconds=used,updated=utc())
        (folder/'log.json').write_text(json.dumps(logs,indent=2)+'\n')
        print(rec,round(used,2),flush=True)
        if len(sys.argv)<=2 and used>=300:break
if __name__=="__main__":
    with tempfile.TemporaryDirectory() as d:main(Path(d))
