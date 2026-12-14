"""Generate the double-scalar transmission runs and interval-independent estimates."""
import csv
from fractions import Fraction as F
from pathlib import Path
from math import factorial
import os
import subprocess
import tempfile
from transit import save

ROOT=Path(__file__).resolve().parents[1]


def proof():
    r=F('.002')
    T=F('.28')
    # Bootstrap ranges and directed analytic estimates on the full slab.
    A=F('1.44')
    L=F('.69')
    low=F('.88')
    high=F('1.02')
    dw=F('.85')
    J=F('1.9')
    v=F('1.416')
    assert 2*(1+3*F('.02')**2-3*r**2)>F('1.414')**2
    assert 2*(1+3*F('.02')**2)<v**2
    u=F('.36')
    eu=sum(u**k/factorial(k) for k in range(11))+u**11/factorial(11)/(1-u/12)
    assert eu<A and 1/eu>L
    assert A*(1+dw*dw/(4*low*A))/low<J
    assert L>dw**2/(4*low)
    Y=F('.43')
    V=r*r*(3+Y*Y/low)
    assert A*V<J and V*high<F('.00002')
    assert 1-A*T*T>low and 1+F('.04')*T<high
    assert F('.04')+2*A*T<dw
    assert T*v+T*T*J*Y/2<Y
    assert F('.938')**2<low and F('1.01')**2>high
    deriv=(v+J*Y*T+dw*Y/(2*low))/F('.938')
    assert deriv<2
    assert F('.02')*T+T*T*(J+2)/2<F('.18')
    slope=2*L*(1-V*high)
    assert slope>F('1.379')
    neg=slope*F('.05')-F('.04')
    assert neg>F('.028')
    # Dimensionless lower bound for Z/r, independent of the radial scale.
    Z=neg*neg/(4*A*high)-r*r*Y*Y/3
    assert Z>F('.00013')
    # sin(y)>=5y/6 on [0,1], exp(-1/3)>0.7.
    assert 1-F(1,3)+F(1,18)-F(1,162)>F('.7')
    gain=J*T*T/2
    impulse=F('.01')*F('1.414')*F('.7')*F(5,6)
    rest=gain*F('.02')*v/(1-gain)
    assert gain<F('.075') and (impulse-rest)/F('1.01')>F('.0058')
    # |s| <= .02 t + 1.95 t^2. Bound the proper-time interval.
    assert 1+F('1.1')*F('.18')>sum(F('.18')**k/factorial(k) for k in range(10))+F('.18')**10/factorial(10)/(1-F('.18')/11)
    integral=lambda t:F('.01')*t*t+F('.65')*t**3
    assert F('.25')+F('1.1')*integral(F('.25'))<F('.2625')
    assert T-integral(T)>F('.2645')
    assert F('.05')*F('1.198')+F('1.01')*F(22,7)/(2*F('.9999'))<F('1.65')
    assert 1-F(11,3)*(r*F('1.01'))**2>F('.9999')**2
    return dict(iteration_gain=gain,source=impulse,loss=rest,
                field_lower=(impulse-rest)/F('1.01'),trap_lower=Z)


def generate(exe):
    with (ROOT/'data/bridge.csv').open() as src:
        radius=next(csv.DictReader(src))['r0']
    runs=[];trace=[];profiles=[]
    for k in (40,80,160,320):
        for alpha in ([1,-1,.5,.1,0] if k==160 else [1]):
            frames=int(k==160 and alpha==1)
            out=subprocess.run([str(exe)],input=f'{k} {radius} {alpha} {frames}\n',
                               stdout=subprocess.PIPE,check=True,text=True).stdout
            for line in out.splitlines():
                kind,*vs=line.split()
                if kind=='r':
                    keys='phi2 clock min_response constraint max_Dw radius Y1'
                    row=dict(n=k*12,alpha=alpha,**dict(zip(keys.split(),map(float,vs),strict=True)))
                    if not alpha:row['min_response']=''
                    runs.append(row)
                    print(row,flush=True)
                elif kind=='t':
                    trace.append(dict(zip('t clock phi2 phi1 radius mean_expansion'.split(),map(float,vs),strict=True)))
                else:
                    profiles.append(dict(zip('t z phi2 radius expansion_max'.split(),map(float,vs),strict=True)))
    save('collar.csv',runs)
    save('collar-history.csv',trace)
    save('collar-profile.csv',profiles)


if __name__=='__main__':
    print({k:float(v) for k,v in proof().items()})
    with tempfile.TemporaryDirectory(prefix='tau-collar-') as tmp:
        exe=Path(tmp)/'collar'
        subprocess.run([os.environ.get('CXX','c++'),'-std=c++17','-O3','-Wall','-Wextra',
                        str(ROOT/'analysis/collar.cpp'),'-o',str(exe)],check=True)
        generate(exe)
