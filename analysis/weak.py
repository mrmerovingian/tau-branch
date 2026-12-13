"""Weak, finite-flux controls with a replaced late characteristic and fresh readout."""
import csv
import math
import subprocess
import tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from statistics import NormalDist

from nonlinear import EPS, END, compile_solver, source, characteristic
from tails import M0, horizon
from transit import DATA, save

GAMMA=horizon(M0)[1]
KNOTS={'directed':(300,600,1440),'sheet':(300,600,830)}
BETAS=(.625,.75,.875)
TAUS=(.002,.01,.05)
WINDOWS=(.005,.01,.02)
N0=.004
STEP=.0001
GATE=.002
THRESHOLD=NormalDist().inv_cdf(.95)
PARAMS='F0 chi_v0 R0 Z0 energy Rc Zc min_R C_U C_V jump crossing'.split()


def cut_data(tmp,model):
    source(tmp/model,model)
    _,data=characteristic((tmp,model,64,.05))
    cuts={}
    for sign in ([1,0] if model=='directed' else [1]):
        run=subprocess.run([tmp/'nonlinear','.05','64',str(END),str(EPS[model]),str(sign),'cuts'],
                           input=data,capture_output=True,text=True,check=True)
        label=model if sign else 'blank'
        for cut in (KNOTS[model] if sign else [300]):
            lines=[s for s in run.stdout.splitlines() if float(s.split()[1])==cut]
            assert len(lines)==361
            cuts[label,cut]='\n'.join(lines)+'\n'
    return cuts


def sample(path):
    """Interpolate only in the smooth post-crossing patch, T >= 0."""
    j=0
    rows=[]
    for i in range(round((GATE+max(WINDOWS))/STEP)+1):
        T=i*STEP
        while j+1<len(path) and path[j+1][1]<T:
            j+=1
        if j+1>=len(path):
            raise ArithmeticError('window exceeds the integrated patch')
        a,b=path[j:j+2]
        f=(T-a[1])/(b[1]-a[1])
        V,_,U,P,r,phi,E=[x+(y-x)*f for x,y in zip(a,b,strict=True)]
        rows.append(dict(T=T,V=V,U=U,P=P,r=r,Y=4*phi/1e-6,E=E))
    return rows


def detector(y,tau,duration,step=STEP):
    # Exact response of a first-order filter to each linear input segment.
    count=round(duration/step)
    assert len(y)>count and abs(count*step-duration)<1e-12
    a=math.exp(-step/tau)
    b=-math.expm1(-step/tau)
    c=1-b*tau/step
    x=energy=0.
    for left,right in zip(y[:count],y[1:count+1],strict=True):
        x=a*x+b*left+c*(right-left)
        energy+=step*(left*left+left*right+right*right)/3
    gain=-math.expm1(-2*duration/tau)/(2*tau)
    snr=abs(x)/math.sqrt(N0*gain)
    ideal=math.sqrt(energy/N0)
    return dict(tau=tau,duration=duration,mu=x,sigma=math.sqrt(N0*gain),snr=snr,
                TV=math.erf(snr/math.sqrt(2)),error=.5*math.erfc(snr/math.sqrt(2)),
                ideal_error=.5*math.erfc(ideal/math.sqrt(2)),N95=x*x/(gain*THRESHOLD**2),
                ideal_N95=energy/THRESHOLD**2,memory=math.exp(-duration/tau))


def solve(tmp,cuts,task):
    model,cut,beta,mode,res,sign,P=task[:7]
    core=task[7] if len(task)>7 else 0.
    cmd=[tmp/'weak',str(res),str(beta),str(int(mode=='psi')),str(sign),str(GAMMA),str(P),str(core)]
    run=subprocess.run(cmd,input=cuts[model,cut],text=True,capture_output=True)
    if run.returncode:
        raise RuntimeError((task,run.stderr))
    raw=[tuple(map(float,r.split())) for r in run.stdout.splitlines()]
    series=sample(raw)
    vals=[p['Y'] for p in series[round(GATE/STEP):]]
    readouts=[detector(vals,tau,d) for tau in TAUS for d in WINDOWS]
    stat=dict(zip(PARAMS,map(float,run.stderr.split()),strict=True))
    first,last=series[0],series[-1]
    params=dict(model=model,cut=cut,beta=beta,mode=mode)
    summary=dict(**params,res=res,sign=sign,P0=P,core=core**8,**stat,
                 Y_H=first['Y'],Y_end=last['Y'],r_H=first['r'],r_end=last['r'],
                 strain=last['r']/first['r']-1,V_end=last['V'],U_end=last['U'],
                 end_clock=raw[-1][1],mu=readouts[5]['mu'],error=readouts[5]['error'])
    if not all(math.isfinite(x) for x in summary.values() if not isinstance(x,str)):
        raise ArithmeticError(task)
    return summary,series,readouts


def focus():
    rows=[]
    with (DATA/'nonlinear-paths.csv').open() as stream:
        for r in csv.DictReader(stream):
            if r['model'] in EPS and float(r['U'])==-32 and float(r['v'])>=300:
                R=float(r['r'])*math.sqrt(1-4*math.pi*float(r['phi'])**2/3)
                z=float(r['Z'])
                rows.append(dict(model=r['model'],v=float(r['v']),R=R,Z=z,max_affine=2*R/z))
    return rows


def main():
    with tempfile.TemporaryDirectory(prefix='tau-weak-') as temp,ThreadPoolExecutor(3) as pool:
        tmp=Path(temp)
        for name in ('scatter','nonlinear','weak'):
            compile_solver(tmp,name)
        cuts={}
        for table in pool.map(lambda m:cut_data(tmp,m),EPS):
            cuts.update(table)
        tasks=[]
        for model,knots in KNOTS.items():
            for cut in knots:
                for beta in BETAS:
                    for mode in ('chi','psi'):
                        key=(model,cut,beta,mode)
                        tasks.extend((*key,res,1,1.) for res in (1,2,4))
                        tasks.append((*key,4,-1,1.))
                        if cut==knots[-1] and mode=='chi':
                            tasks.extend((*key,4,1,1.,s) for s in (.5,.25,.125,.0625))
                        if cut==knots[-1] and beta==.75:
                            tasks.extend((*key,4,1,p) for p in (.64,1.44))
        tasks.append(('blank',300,.75,'chi',4,0,1.))
        summaries,paths,detectors=[],[],[]
        pairs={}
        for summary,series,readouts in pool.map(lambda task:solve(tmp,cuts,task),tasks):
            summaries.append(summary)
            if summary['res']!=4 or summary['P0']!=1 or summary['core']:
                continue
            key=tuple(summary[k] for k in ('model','cut','beta','mode'))
            if summary['sign']==-1:
                for a,b in zip(pairs.pop(key),series,strict=True):
                    for k in a:
                        assert a[k]==(-b[k] if k=='Y' else b[k])
            elif summary['sign']==1:
                pairs[key]=series
                pars=dict(zip(('model','cut','beta','mode'),key,strict=True))
                paths.extend({**pars,**p} for p in series)
                detectors.extend({**pars,**d} for d in readouts)
        assert not pairs
    save('weak.csv',summaries)
    save('weak-paths.csv',paths)
    save('weak-detector.csv',detectors)
    save('weak-focus.csv',focus())
    print(len(summaries),'runs,',len(paths),'post-crossing samples,',len(detectors),'detector settings')
    for m in EPS:
        a=[r for r in detectors if r['model']==m and r['tau']==.01 and r['duration']==.02]
        print(m,{k:(min(r[k] for r in a),max(r[k] for r in a)) for k in ('error','ideal_error','N95','TV')})


if __name__=='__main__':
    main()
