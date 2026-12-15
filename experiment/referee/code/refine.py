import hashlib,subprocess,tempfile,time,resource
from run import compile_solver,utc
from analyse import Path,dest,load,np,json,csv,sha,summary,qualify
with (dest/'flags.csv').open() as f:
    ids=set(int(float(a['id'])) for a in csv.DictReader(f))
flags=ids.copy()
report=json.loads((dest/'result.json').read_text())
for k in ('gap','strong'):ids.add(report['final'][k]['id'])
with tempfile.TemporaryDirectory() as where:
    tmp=Path(where)
    opts,h=compile_solver(tmp)
    text=Path('code/stress.cpp').read_text()
    (tmp/'profile.hpp').write_text(text[text.index('struct Profile'):text.index('struct Sample')])
    subprocess.run(opts[:-1]+['code/refine.cpp','-I',where,'-o',where+'/refine'],check=True)
    t=time.perf_counter()
    cpu=lambda:sum(resource.getrusage(resource.RUSAGE_CHILDREN)[:2])
    start=cpu()
    with (dest/'refinements.csv').open('wb') as f:
        subprocess.run([where+'/refine'],input=(' '.join(str(i) for i in sorted(ids))+'\n').encode(),stdout=f,check=True)
    elapsed=time.perf_counter()-t;used=cpu()-start
with (dest/'refinements.csv').open() as f:
    keys=f.readline().strip().split(',')
    a=np.loadtxt(f,delimiter=',')
assert (a[::9,0]==[-1]+sorted(ids)).all()
assert np.isfinite(a).all()
series=[load(a[i::9],keys) for i in range(9)]
data=dict(special_id_minus1="0.79 #81837",wall=elapsed,cpu=used,date=utc(),flagged=len(flags),additional=len(ids-flags),
          sha=sha((dest/'refinements.csv').read_bytes()),hashes={k:sha(Path('code',k).read_bytes()) for k in ['refine.cpp','refine.py','analyse.py']})
subset=np.isin(series[0]['id'],list(flags))
data['grids']={int(s['N'][0]):summary(s,subset) for s in series}
keep,gates=qualify(series[-3:])
data['final_gates_including_controls']=gates
data['retained_flags']=int((keep&subset).sum())
data['old_deltaG']=[float(s['deltaG'][0]) for s in series]
data['old_gap']=[float(s['gap'][0]) for s in series]
with (dest/'resolved.csv').open('w') as f:
    w=csv.writer(f);cols=['id','N','signs','quality','x','b','G','bound','gap','strong','deltaG','balance','K0','K1','ru']
    w.writerow(cols+['flagged','pass_last_three'])
    for i in range(len(ids)+1):
        for s in series:w.writerow([s[k][i] for k in cols]+[subset[i],keep[i]])
(dest/'resolution.json').write_text(json.dumps(data,indent=2)+'\n')
print(data)
