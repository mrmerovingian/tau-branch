"""Nonlinear Einstein-Maxwell-Klein-Gordon runs. Charge is local to the collar."""
import csv
from pathlib import Path
import os
import subprocess
import tempfile
from transit import save

ROOT=Path(__file__).resolve().parents[1]


def generate():
    with (ROOT/'data/charge-constraints.csv').open() as f:
        r0=next(csv.DictReader(f))['r0']
    result=[]
    history=[]
    with tempfile.TemporaryDirectory(prefix='tau-maxwell-') as temp:
        exe=Path(temp)/'evolve'
        subprocess.run([os.environ.get('CXX','c++'),'-O3','-std=c++17','-Wall','-Wextra',
                        str(ROOT/'analysis/collar.cpp'),'-o',str(exe)],check=True)
        cases=[(40,.01,.35),(80,.01,.35),(160,.01,.35),(160,.01,-.35),
               (160,0,.35),(160,.005,.35),(160,.01,0),(320,.01,.35)]
        for k,q,alpha in cases:
            out=subprocess.run([str(exe),'--charged'],input=f'{k} {r0} {alpha} 1 {q}\n',
                               text=True,capture_output=True,check=True)
            trace=[]
            for line in out.stdout.splitlines():
                tag,*numbers=line.split()
                row=dict(n=24*k,q=q,alpha=alpha)
                if tag=='t':
                    keys='t clock phi2 phi1 radius mean_expansion'.split()
                    trace.append(row|dict(zip(keys,map(float,numbers),strict=True)))
                else:
                    assert tag=='r'
                    keys='late_phi2 tau min_response residual dw_max radius Y1'.split()
                    row.update(zip(keys,map(float,numbers),strict=True))
                    if alpha==0:row['min_response']=''
                    row['read']=trace[130]['phi2']
                    assert abs(trace[130]['t']-.26)<1.e-10
                    result.append(row)
                    print(row,flush=True)
            if k==160 and alpha==.35:history.extend(trace)
    save('charge.csv',result)
    save('charge-history.csv',history)


if __name__=='__main__':generate()
