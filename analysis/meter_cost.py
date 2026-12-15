"""Gaussian meter with an explicit kick on a canonical mode, units hbar*omega.
See notes/meter-cost.md. No fit and no physical length scale assumed.
"""
import csv
from math import asin, erf, pi, sin, sqrt
from pathlib import Path
from statistics import NormalDist

DATA=Path(__file__).resolve().parents[1]/'data'
GOALS=(.95,.99,.999)
N=NormalDist()


def write(suffix,rows):
    with (DATA/('meter'+suffix+'.csv')).open('w',newline='') as f:
        out=csv.DictWriter(f,list(rows[0]),lineterminator='\n')
        out.writeheader()
        out.writerows(rows)


def optimal(t,q):
    a=(t/q)**2
    lo,hi=0.,min(1.,a/2)
    for _ in range(80):
        v=(lo+hi)/2
        if 1+1/(a-v)**2 < 1/v**2:
            lo=v
        else:
            hi=v
    v=(lo+hi)/2
    back=1/(4*(a-v))
    prepare=(v-1)**2/(4*v)
    return v,prepare,back


def cost():
    for target in GOALS:
        q=N.inv_cdf(target)
        angle=asin(2*target-1)
        for j in range(-80,81):
            t=10**(j/40)
            v,prep,kick=optimal(t,q)
            m=erf(t/sqrt(2*v))
            delta=2*target-1
            yield dict(target=target,gauss_lower=(m*asin(delta/m))**2/(4*t*t),t=t,q=q,v=v,preparation=prep,kick=kick,signal=t*t/4,
                       total=prep+kick+t*t/4,no_squeeze=1/(4*((t/q)**2-1)) if t>q else '',
                       lower=angle**2/(4*t*t),ceiling=N.cdf(t),min_total=(sqrt(1+q*q)-1+q)/2,
                       opt_t=sqrt(q*q/sqrt(1+q*q)+q))


def scale():
    with (DATA/'comoving-finite.csv').open() as f:
        finite=list(csv.DictReader(f))
    for c in (finite[0],finite[64],finite[-1]):
        # V is the effective volume of the sampling function. The radius
        # labels a ball with the same volume, not the detector support.
        for radius in (.001,.003,.01):
            V=4*pi/3*radius**3
            for k in range(13):
                A=200e-12*10**(-k)
                lower=sqrt(2)*A*1.014*float(c['d'])
                upper=sqrt(2)*A*1.8e-6
                for omega in (1.015,100.,1000.):
                    coef=sqrt(omega*V/(4*pi))
                    q=N.inv_cdf(.95)
                    yield dict(x=c['x'],radius=radius,V=V,k=k,A=A,omega=omega,lo=lower,hi=upper,
                               minL=q/(upper*coef),enoughL=q/(lower*coef))


def budget(integral,target=.95):
    """Minimise initial energy plus final kick at fixed maximum response."""
    if not integral:
        return ''
    q=N.inv_cdf(target)
    return (sqrt(1+q*q)-1+q*sqrt(1+1/integral**2))/2


def pulse():
    for j in range(161):
        phase=j*pi/40
        gain=sin(phase/2)/(phase/2) if j else 1.
        if j and j%80==0:
            gain=0.
        shear=(phase-sin(phase))/(phase**2) if j else 0.
        # In the oscillator example hbar=omega=1, Var(P_M)=1, g0=1/phase,
        # pure vacuum input v=1, signal t=2. Correct the shear by readout.
        box=abs(phase*gain)
        turns,r=divmod(j,40)
        switched=2*turns+2*sin(pi*r/80)
        yield dict(phase=phase,gain=gain,shear=shear,kick=.5*gain**2,
                   box=box,switched=switched,cost_box=budget(box),cost_switch=budget(switched),
                   fixed=.5*(1+erf(abs(gain)/sqrt(.25+.5*gain**2))),
                   raw=.5*(1+erf(abs(gain)/sqrt(.25+.5*gain**2+shear**2))))


if __name__=='__main__':
    for suffix,make in [('-cost',cost),('-scale',scale),('-pulse',pulse)]:
        rows=list(make())
        write(suffix,rows)
        print(suffix,len(rows))
