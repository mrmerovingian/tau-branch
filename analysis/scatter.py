"""Signal from the collapsing star, parent-side scattering and null focusing."""
import csv
import math
import os
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import subprocess
import tempfile
from transit import save, K, ROOT, rk

ALPHA=1e-6


def emission(exe,n,alpha,bit=1):
    job=subprocess.run([str(exe),str(n),str(bit),str(alpha),'0','.08','.86','0','0','surface'],
                       capture_output=True,text=True,check=True)
    return [(float(r['eta']),float(r['psi'])) for r in csv.DictReader(job.stdout.splitlines())]


def perturbation(exe,n):
    control=emission(exe,n,0)
    def delta(alpha):
        return [(t,w-v) for (t,v),(s,w) in zip(control,emission(exe,n,alpha),strict=True)]
    return delta(ALPHA),delta(10*ALPHA)
from tails import gravity,metric,M0

END=2200
R0=1.59
D=4*math.pi/3


def solve_ray(profile,alpha=ALPHA):
    """Characteristic constraint with prescribed psi(v(lambda)) on one outgoing ray.
    Dlt is the difference in Einstein-frame radius, excess is -rho_lambdabar - 1.
    """
    def data(a,b,t):
        return (alpha*((1-t)*a[3]+t*b[3]),alpha*((1-t)*a[4]+t*b[4]))
    def rate(state,p,d):
        y,logq,dlt,excess=state
        q=math.exp(logq)
        rho=y+dlt
        if not rho>1: raise ArithmeticError('focusing caustic')
        z=D*(p/rho)**2
        B=1/(1+z)
        return (-q,-gravity(y,M0),q*B*(z-excess),
                4*math.pi*(d+p*B*q*(1+excess)/rho)**2/(q*rho))
    state=(R0,math.log(-metric(R0,M0)/2),0.,0.)
    history=[]
    def moved(a,t,d):
        return tuple(f+t*g for f,g in zip(a,d))
    for a,b in zip(profile,profile[1:]):
        if b[0]<=0:continue
        h=b[0]-max(a[0],0)
        start=1-h/(b[0]-a[0])
        mid=data(a,b,(1+start)*.5)
        last=data(a,b,1.)
        p=rate(state,*data(a,b,start))
        q=rate(moved(state,h/2,p),*mid)
        r=rate(moved(state,h/2,q),*mid)
        s=rate(moved(state,h,r),*last)
        state=moved(state,h/6,[e+2*f+2*g+l for e,f,g,l in zip(p,q,r,s)])
        y,logq,dlt,excess=state
        wave,deriv=last
        rho=y+dlt
        z=D*(wave/rho)**2
        # Jordan-frame radial velocity minus the background value -1.
        shift=-math.expm1(-1.5*math.log1p(z))-excess/(1+z)**1.5
        shift+=D*wave*deriv/(rho*math.sqrt(1+z)*math.exp(logq))
        history.append((b[0],alpha*b[1],alpha*b[2],wave,deriv,math.exp(logq),excess,shift,dlt))
    return history


def at(series,x):
    h=series[1][0]-series[0][0]
    i=min(len(series)-2,max(0,int((x-series[0][0])/h)))
    a,b=series[i:i+2]
    assert a[0]-1e-8<=x<=b[0]+1e-8
    t=(x-a[0])/(b[0]-a[0])
    return tuple((1-t)*p+t*q for p,q in zip(a,b))


def fit(hist,col,left,right):
    samples=[(math.log(v),math.log(abs(at(hist,v)[col]))) for v in range(left,right+1,4)]
    mean=sum(x for x,_ in samples)/len(samples)
    return -sum((x-mean)*y for x,y in samples)/sum((x-mean)**2 for x,_ in samples)


def first(hist,col):
    for a,b in zip(hist,hist[1:]):
        x,y=abs(a[col]),abs(b[col])
        if x<1<=y:return a[0]+(b[0]-a[0])*(1-x)/(y-x)
    return -1.


def propagate(exe,path,h=.05,mult=1,end=END):
    job=subprocess.run([str(exe),str(h),str(end),str(path),str(mult),'640'],
                       capture_output=True,text=True,check=True)
    return [tuple(map(float,r.split())) for r in job.stdout.splitlines()]


def compute(exe,path,model,n,h):
    profile=propagate(exe,path,h)
    hist=solve_ray(profile)
    record=dict(model=model,N=n,h=h,outer1000=at(hist,1000)[1],
                incoming1000=at(hist,1000)[4],outer2000=at(hist,2000)[1],
                incoming2000=at(hist,2000)[4],p_early=fit(hist,1,800,1200),
                p_late=fit(hist,1,1600,2100),p_outer_d=fit(hist,2,1600,2100),
                p_inner_d=fit(hist,4,1600,2100),v_focus=first(hist,6),
                v_radial=first(hist,7),d_radius=hist[-1][8])
    print(model,n,h,*(format(x,'.6g') for x in list(record.values())[3:]),flush=True)
    series=[]
    if n==1600 and h==.05 and model in ('directed','sheet'):
        fields=('v','outer','outer_d','inner','inner_d','q','excess','shift','d_radius')
        for v in range(10,END,5):
            series.append(dict(model=model,**dict(zip(fields,at(hist,v)))))
    return record,series


def main():
    with tempfile.TemporaryDirectory(prefix='tau-scattering-') as temp:
        tmp=Path(temp)
        a,b=tmp/'surface',tmp/'exterior'
        for name,out in [('transit',a),('scatter',b)]:
            subprocess.run([os.environ.get('CXX','c++'),'-std=c++17','-O3',
                            ROOT/'analysis'/(name+'.cpp'),'-o',out],check=True)
        sizes=[800,1200,1600]
        with ThreadPoolExecutor(3) as pool:
            sources=list(pool.map(lambda n:perturbation(a,n),sizes))
        def emit(t):
            z=(t+1)/.04
            return -math.exp(1-1/(1-z*z)) if abs(z)<1 else 0.
        jobs=[]
        surface=[]
        for n,(pert,scaled) in zip(sizes,sources):
            for model,data in [('directed',pert),('scaled',[(t,w/100) for t,w in scaled]),
                               ('sheet',[(t,emit(t)) for t,_ in pert])]:
                path=tmp/f'{model}-{n}'
                path.write_text(''.join(f'{t} {w}\n' for t,w in data))
                if n==1600:
                    for h in ([.1,.05,.025] if model!='scaled' else [.05]):
                        jobs.append((b,path,model,n,h))
                elif model=='directed':
                    jobs.append((b,path,model,n,.05))
            for (t,w),(_,v) in zip(pert,scaled):
                surface.append(dict(N=n,eta=t,psi=ALPHA*w,scaled=ALPHA*v/100))
        blank=emission(a,800,ALPHA,0)
        assert all(x==0 for _,x in blank)
        # With the curvature potential disabled, no returning derivative.
        flat=propagate(b,tmp/'directed-1600',.1,0,120)
        assert all(p[2]==p[4]==0 for p in flat)
        with ThreadPoolExecutor(3) as pool:
            results=list(pool.map(lambda args:compute(*args),jobs))
    save('scatter-source.csv',surface)
    save('scatter.csv',[s for s,_ in results])
    save('scatter-paths.csv',[p for _,data in results for p in data])


if __name__=='__main__':
    main()
