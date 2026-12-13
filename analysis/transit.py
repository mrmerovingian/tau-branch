"""End-to-end paired runs and independent parent-side null flux calibration."""
import csv
import math
import os
import subprocess
import tempfile
from concurrent.futures import ThreadPoolExecutor
from functools import lru_cache
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT/'data'
K = 2.13
LEVELS = (0., .05, .10, .15, .20, .24)
CASES = [(.08,0.)]+[(dt,q) for dt in (.08,.04) for q in LEVELS[1:]]
N = 1200


def rk(f,t,y,h):
    def add(a,d):
        return tuple(v+d*b for v,b in zip(y,a))
    a=f(t,y)
    b=f(t+h/2,add(a,h/2))
    c=f(t+h/2,add(b,h/2))
    e=f(t+h,add(c,h))
    return add([i+2*j+2*k+l for i,j,k,l in zip(a,b,c,e)],h/6)


@lru_cache(maxsize=None)
def before(dt):
    def f(t,z):
        x=z[0]
        r=(1+x*x)**(1/3)
        return 1.5*math.sqrt(K)*r, r/(1-math.sqrt(K)*x/(r*r))
    z=0.,0.
    h=(.6-dt)/8192
    for i in range(8192):
        z=rk(f,i*h,z,h)
    x,v=z
    r=(1+x*x)**(1/3)
    p=math.sqrt(K)*x/(r*r)
    return r,p,1-p,K/2,v


def surface(dt,q,n=2048,clock=True):
    # v is not integrated beyond the first pole. The other four equations
    # are regular at b=0 and can be used to bracket the first zero.
    def rhs(t,z):
        r,p,b,m,v=z
        w=q*8/(3*dt)*math.sin(math.pi*t/dt)**4
        db=m/r-2*K/r**4
        return r*p,-db-w/(r*r),db,w*b/r,r/b if clock else 0.
    z=before(dt)
    h=dt/n
    for i in range(n):
        z=rk(rhs,i*h,z,h)
        if clock and z[2]<=0:
            raise ArithmeticError("Parent advanced time diverges")
    return z


def critical(dt):
    a,b=0.,1.10
    assert surface(dt,a,512,False)[2]>0>surface(dt,b,512,False)[2]
    for _ in range(35):
        mid=.5*(a+b)
        if surface(dt,mid,512,False)[2]>0:
            a=mid
        else:
            b=mid
    return (a+b)/2


def calibration():
    rows=[]
    for dt in (.08,.06,.04):
        cutoff=critical(dt)
        assert surface(dt,cutoff-5e-6,4096,False)[2]>0>surface(dt,cutoff+5e-6,4096,False)[2]
        for dose in LEVELS:
            r,p,b,m,v=surface(dt,dose,4096)
            assert abs(1-2*m/r+K/r**4-b*(2*p+b))<2e-12
            rows.append(dict(duration=dt,dose=dose,r_end=r,speed=p,b_end=b,
                             mass_added=m-K/2,v_end=v,critical=cutoff))
    return rows


def run(exe,dt,q,sign=1,n=N,alpha=1e-6,join=.86,empty=False,maps=False,profile=None,detach=1.46):
    job=subprocess.run([str(exe),str(n),str(sign),str(alpha),str(q),str(dt),
                        str(join),str(int(empty)),str(int(maps))]+([str(profile),str(detach)] if profile else []),text=True,
                       capture_output=True,check=True)
    rows=[]
    for r in csv.DictReader(job.stdout.splitlines()):
        code=r.pop('map')
        row={key:float(v) for key,v in r.items()}
        assert all(math.isfinite(v) for v in row.values())
        rows.append(dict(row,map=code))
    return rows


def interp(rows,x,key,variable='eta'):
    i=min(range(len(rows)),key=lambda j:abs(rows[j][variable]-x))
    st=max(0,min(len(rows)-5,i-2))
    sub=rows[st:st+5]
    return sum(r[key]*math.prod((x-b[variable])/(r[variable]-b[variable])
              for b in sub if b is not r) for r in sub)


def describe(rows,dt,q,n,join=.86):
    b=min(rows,key=lambda r:abs(r['eta']))
    ready=[r for r in rows if r['eta']>=join]
    start=ready[0]
    peak=max(ready,key=lambda r:r['Y'])
    guard=min(r['Y'] for r in ready if r['eta']<=peak['eta'])
    at_end=interp(rows,1.60,'gs','vs')-interp(rows,1.60,'hs','vs')*interp(rows,1.60,'As','vs')
    entry=[r for r in rows if -1.04<=r['eta']<=-.96]
    return dict(duration=dt,dose=q,N=n,join=join,
                source_untrapped=min(r['gs']+r['As']*r['hs'] for r in entry),
                incoming=interp(rows,-.5,'inner'),bounce_A=b['A0'],bounce_rate=b['pi0'],
                outgoing=interp(rows,.5,'inner'),exit=interp(rows,1.,'outer'),b_end=at_end,
                precursor=start['outer'],arrival=peak['T'],peak=peak['Y'],lowest_before=guard,
                min_F4=min(r['F4'] for r in ready),minL=min(r['minL'] for r in rows),
                minG=min(r['minG'] for r in rows),minB=min(r['minB'] for r in rows),
                **{key:max(r[key] for r in rows) for key in ('cR','ch','cK','cf')})


def pair(exe,dt,q):
    pos=run(exe,dt,q,maps=True)
    neg=run(exe,dt,q,-1)
    assert len(pos)==len(neg)
    for a,b in zip(pos,neg):
        for k in ('As','hs','gs','A0','h0','T','F4'):
            assert a[k]==b[k]
        for k in ('inner','outer','phi0','pi0','Y'):
            assert a[k]==-b[k]
    waves=[dict(duration=dt,dose=q,eta=a['eta'],time=a['T'],Y1=a['Y'],Y0=b['Y'])
           for a,b in zip(pos,neg) if a['F4']>0]
    path=[dict(duration=dt,dose=q,eta=r['eta'],radius=r['As'],central=r['pi0'],
               incident=r['front'],Y=r['Y'],profile=r['map']) for r in pos if r['map']]
    return describe(pos,dt,q,N),waves,path


def checks(exe,dt,q,n,kind):
    join=.82 if kind=='early' else .86
    z=run(exe,dt,q,sign=0 if kind=='blank' else 1,n=n,
          alpha=0. if kind=='test_field' else 1e-6,join=join,empty=kind=='empty')
    s=describe(z,dt,q,n,join)
    if kind=='blank':
        assert all(r['Y']==r['phi0']==r['inner']==r['outer']==0 for r in z)
    return dict(s,control=kind)


def save(file,rows):
    with (DATA/file).open('w',encoding='utf8',newline='') as stream:
        w=csv.DictWriter(stream,fieldnames=list(rows[0]),lineterminator='\n')
        w.writeheader()
        for row in rows:
            w.writerow({k:format(v,'.12g') if isinstance(v,float) else v for k,v in row.items()})


def main():
    reference=calibration()
    save('parent-flux.csv',reference)
    with tempfile.TemporaryDirectory(prefix='tau-cross-') as tmp:
        exe=Path(tmp)/'transit'
        subprocess.run([os.environ.get('CXX','c++'),'-std=c++17','-O3',
                        ROOT/'analysis/transit.cpp','-o',exe],check=True)
        with ThreadPoolExecutor(max_workers=4) as pool:
            models=list(pool.map(lambda c:pair(exe,*c),CASES))
            save('transit.csv',[s for s,_,_ in models])
            save('transit-wave.csv',[r for _,w,_ in models for r in w])
            save('transit-map.csv',[r for _,_,p in models for r in p])
            controls=[(dt,q,n,'mesh') for dt,q in [(.08,0.),(.08,.24),(.04,.24)]
                      for n in (400,800,1600)]
            controls+=[(.08,q,N,kind) for q in (0.,.24)
                       for kind in ('test_field','blank','empty','early')]
            extra=list(pool.map(lambda c:checks(exe,*c),controls))
            save('transit-checks.csv',extra)
    for s,_,_ in models:
        print(s['duration'],s['dose'],round(s['peak'],7),round(s['arrival'],6),s['b_end'])


if __name__=='__main__':
    main()
