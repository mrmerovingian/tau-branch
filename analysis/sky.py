"""Evolve equal-stress Cauchy data and compare messages at fixed central proper times."""
from functools import lru_cache
from math import cos,sin,asinh,tan,pi
import os
from pathlib import Path
import subprocess
import tempfile
from sky_constraints import conformal,bump
from transit import save

ROOT=Path(__file__).resolve().parents[1]
MODELS={'A':(-.36,1.1),'B':(-.15,1.3)}
KEYS='step eta tau phi velocity lapse volume_radius center_mass_term equator_radius equator_mass peak_mass_term angular mixed pole match'.split()
PROFILE='step eta chi phi radius mass_term expansion_out expansion_in'.split()


def centers(case,count):
    return [MODELS[case][1]+(i-(count-1)/2)*.05 for i in range(count)]


def proper(eta,initial):
    return asinh(tan(eta))-asinh(tan(initial))


def linear(case,count,word,noise,eta):
    start,_=MODELS[case]
    u=eta-start
    f=noise*bump(u,.91,.07)
    for i,c in enumerate(centers(case,count)):
        f+=(1-2*((word>>(count-1-i))&1))*bump(u,c,.08 if count==1 else .021)
    return sin(u)*cos(eta)/cos(start)**2*f


@lru_cache(maxsize=12)
def initial_data(case,n,eps,noise,count):
    start,_=MODELS[case]
    cs=centers(case,count)
    signal=lambda x:sum(bump(x,c,.08 if count==1 else .021) for c in cs)
    # The Hamiltonian equation depends on a_i*Pi. The physical Pi in the
    # evolution is not rescaled.
    psi=conformal(eps*cos(.36)/cos(start),n,noise,signal)
    return ' '.join(map(str,psi))


def execute(exe,case,n,eps,noise,count,word,frames=False):
    start,center=MODELS[case]
    payload=f'{n} {eps} {word} {noise} {int(frames)} {count} {start} {center}\n'
    payload+=initial_data(case,n,eps,noise,count)
    output=subprocess.run([str(exe)],input=payload,text=True,check=True,stdout=subprocess.PIPE).stdout
    ts=[];xs=[]
    for row in output.splitlines():
        tag,*vals=row.split()
        if tag=='end':break
        if tag=='t':
            p=dict(zip(KEYS,map(float,vals),strict=True))
            p['reference']=eps*linear(case,count,word,noise,p['eta'])
            ts.append(p)
        else:
            assert tag=='x'
            xs.append(dict(zip(PROFILE,map(float,vals),strict=True)))
    assert len(ts)==round((center+.1)/.005)+1
    return ts,xs


def point(rows,t,target):
    """Degree five local interpolation used only to compare common clocks."""
    i=min(range(len(rows)),key=lambda k:abs(rows[k]['tau']-t))
    lo=min(len(rows)-6,max(i-2,0))
    out=0
    for j in range(lo,lo+6):
        p=rows[j][target]
        for k in range(lo,lo+6):
            if j!=k:
                p*=(t-rows[k]['tau'])/(rows[j]['tau']-rows[k]['tau'])
        out+=p
    return out


def summarize(case,n,eps,noise,count,word,rows):
    start,center=MODELS[case]
    last=rows[-1]
    results=[]
    for j,c in enumerate(centers(case,count)):
        when=proper(c+start,start)
        bit=(word>>(count-1-j))&1
        measured=point(rows,when,'phi')
        ref=eps*linear(case,count,word,noise,c+start)
        results.append(dict(case=case,n=n,epsilon=eps,background=noise,bits=count,word=word,
                    slot=j,bit=bit,tau=when,eta=point(rows,when,'eta'),phi=measured,
                    reference=ref,response=(1-2*bit)*measured/(eps or 1),
                    deviation=measured-ref,at_start=rows[0]['volume_radius'],
                    minimum=min(r['volume_radius'] for r in rows),at_end=last['volume_radius'],
                    initial_mass=rows[0]['equator_mass'],
                    **{k:last[k] for k in KEYS[-5:]}))
    return results


def experiments():
    for case in MODELS:
        yield case,1280,0.,0.,1,0
        for n in (640,1280,2560,5120):
            for bit in (0,1):
                yield case,n,.08,.6,1,bit
        for eps in (.005,.01,.02,.04,.08):
            yield case,2560,eps,0.,1,0
        yield case,2560,.08,0.,1,1
    for word in range(8):
        yield 'B',5120,.08,.6,3,word
    for n in (2560,7680):
        for word in (2,5):
            yield 'B',n,.08,.6,3,word


def generate(exe):
    summary=[];history=[];packet=[];archive=[]
    for case,n,eps,noise,count,word in experiments():
        frames=n==5120 and count==1 and word==0
        ts,xs=execute(exe,case,n,eps,noise,count,word,frames)
        result=summarize(case,n,eps,noise,count,word,ts)
        summary.extend(result)
        print(case,n,eps,noise,count,word,[round(p['response'],9) for p in result],
              'angular/mixed',format(ts[-1]['angular'],'.3g'),format(ts[-1]['mixed'],'.3g'),flush=True)
        if frames:packet.extend(dict(case=case,**p) for p in xs)
        if n==5120 and count==1:
            history.extend(dict(case=case,bit=word,**p) for p in ts)
        if n==5120 and count==3:
            archive.extend(dict(word=word,**p) for p in ts if p['eta']>.99)
    for name,rows in [('sky-runs',summary),('sky-history',history),('sky-packet',packet),
                      ('sky-archive',archive)]:
        save(name+'.csv',rows)


if __name__=='__main__':
    with tempfile.TemporaryDirectory(prefix='tau-sky-') as directory:
        exe=Path(directory)/'sky'
        subprocess.run([os.getenv('CXX','c++'),'-std=c++17','-O3','-Wall','-Wextra',
                        str(ROOT/'analysis/sky.cpp'),'-o',str(exe)],check=True)
        generate(exe)
