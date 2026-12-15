"""Exploratory sign test after the main run. Work only on a copy when rebuilding."""
from score import out, calc, read, compare, np, json, hashlib, Path, cases
import subprocess,time,resource,gzip
tmp=Path('../tmp/run079')
tmp.mkdir(exist_ok=True,parents=True)
txt=Path('sim/differences.hpp').read_text()
key='o.G=max(o.G,sq(L*g.f/c));'
assert txt.count(key)==1
(tmp/'measured.hpp').write_text(txt.replace(key,key+'\n        if(i==start)measured={ray[i].r,L*g.r/c};'))
flags=['clang++','-std=c++17','-O3','-ffp-contract=off','-Wall','-Wextra']
exe=tmp/'sign'
subprocess.run(flags+['-I',str(tmp),'sim/sign.cpp','-o',str(exe)],check=True)
main=[calc(read('main',n)) for n in (64,128,256)]
keep,_=compare(*main)
keep[json.loads((out/'overlap.json').read_text())['lost']]=False
above=np.flatnonzero(keep&(main[-1]['b']>1))
assert len(above)==1607
meta={'purpose':'post hoc local direction control','threads':10,'flags':flags,'seed_main':20261215,'seed_direction':20261216,
      'sources':{k:hashlib.sha256(Path('sim/'+k).read_bytes()).hexdigest() for k in ('sign.cpp','sign.py','evolve.cpp','differences.hpp','score.py')},'runs':[]}
def run(name,ids,n,reverse):
    np.savetxt(tmp/'sign.ids',ids,fmt='%d')
    path=tmp/(name+str(n)+'.csv')
    cpu=lambda:sum(resource.getrusage(resource.RUSAGE_CHILDREN)[:2])
    start=time.perf_counter();used=cpu()
    with path.open('w') as stream:
        subprocess.run([str(exe),str(n),str(int(reverse)),str(tmp/'sign.ids')],stdout=stream,check=True)
    t=time.perf_counter()-start;used=cpu()-used
    data=path.read_bytes()
    (out/(path.name+'.gz')).write_bytes(gzip.compress(data,compresslevel=5,mtime=0))
    with path.open() as stream:a=calc(dict(zip(stream.readline().strip().split(','),np.loadtxt(stream,delimiter=',').T)))
    assert np.array_equal(a['id'],ids)
    assert (a['d_initial']>0).all() and ((a['p_initial']<0)==reverse).all()
    m=a['signs']
    assert (a['gap'][m]>0).all() and (a['strong'][m]>0).all()
    meta['runs'].append(dict(name=name,N=n,wall_seconds=t,cpu_seconds=used,csv_sha256=hashlib.sha256(data).hexdigest(),**cases(a)))
    return a
for name,ids,reverse in [('above',above,False),('direction',np.arange(4096),True)]:
    series=[run(name,ids,n,reverse) for n in (128,256,512)]
    ok,gates=compare(*series)
    a=series[-1]
    b=a['b'][ok];s=a['s0'][ok];r=a['r0'][ok]
    sign_stable=np.abs(s)>2*abs(s-series[-2]['s0'][ok])
    chord=(b*b+b*r+r*r)/3
    lower=(3*b-np.sqrt(12-3*b*b))/2
    meta[name]=dict(gates=gates,stable_slope=int(sign_stable.sum()),contracting=int((s<0).sum()),
        min_slope=float(s.min()),max_slope=float(s.max()),min_b=float(b.min()),max_b=float(b.max()),
        above_one=int((b>=1).sum()),min_slope_gap=float((s-lower).min()),
        min_integral_gap=float((1-chord).min()),min_J_gap=float((a['J'][ok]-chord).min()))
    print(name,meta[name],flush=True)
(out/'direction.json').write_text(json.dumps(meta,indent=2)+'\n')
