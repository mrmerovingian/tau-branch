"""Nonlinear radiation, energy transfer and readout in a finite region after the bounce."""
from pathlib import Path
import csv
import io
import os
import subprocess
import tempfile
import math
from itertools import groupby
from transit import rk,save
from branch import K,LAM,C,bg

ROOT=Path(__file__).resolve().parents[1]
OMEGA=3*math.sqrt(LAM)
D0=(K+2*LAM)/(2*LAM)
MASS=1e-12


def launch(closed=False):
    with tempfile.TemporaryDirectory(prefix='tau-pulse-') as directory:
        prog=Path(directory)/'pulse'
        subprocess.run([os.getenv('CXX','c++'),'-std=c++17','-O2','-Wall','-Wextra',
                        str(ROOT/'analysis/pulse.cpp'),'-o',str(prog)],check=True)
        result=subprocess.run([str(prog)]+(['closed'] if closed else []),check=True,text=True,stdout=subprocess.PIPE)
    source=csv.DictReader(io.StringIO(result.stdout))
    rows=({k:float(v) for k,v in r.items()} for r in source)
    for key,group in groupby(rows,lambda r:(int(r['bit']),int(r['n']),r['mass'],r['noise'])):
        yield key,list(group)


def initial(row):
    a,A,P,L,Z,d,J,G,t=(row[k] for k in ('a','A','P','L','Z','deficit','J','G','t'))
    gamma=1-d
    e=d*(2-d)/a**2
    de=-2*e-2*gamma*J/a
    b=gamma*L-A
    h=gamma*Z-P
    dk=(P*P+e-3*LAM*A*A-3*(C+row['delta_C'])/A**4)*b+A*(2*P*h+de)+a*G/A**3
    return (e,de,row['K']-K,dk),(A**3-bg(t)**3,3*A*A*P-D0*OMEGA*math.sinh(OMEGA*t),
                                  3*A*A*b,6*A*P*b+3*A*A*h)


def background(t):
    return 1+D0*(math.cosh(OMEGA*t)-1),D0*OMEGA*math.sinh(OMEGA*t)


def future(row,targets,n=160):
    (e,de,delta,dk),state=initial(row)
    def rhs(t,z):
        da,dv,X,V=z
        A=(background(t)[0]+da)**(1/3)
        return (dv,9*LAM*da+4.5*delta-6*e*A,V,9*LAM*X+4.5*dk-6*de*A-2*e*X/A**2)
    t=row['t']
    for end in targets:
        count=max(1,math.ceil(abs(end-t)*n))
        dt=(end-t)/count
        for j in range(count):
            state=rk(rhs,t+j*dt,state,dt)
        t=end
        x0,xp0=background(t)
        x=x0+state[0]
        A=x**(1/3)
        P=(xp0+state[1])/(3*A*A)
        b=state[2]/(3*A*A)
        h=state[3]/(3*A*A)-2*P*b/A
        rho=((3*A+b)*(P*P+e)+A*(2*P*h+de))/(A*A*(A+b))
        yield dict(t=t,A=A,P=P,L=(A+b)/(1-row['deficit']),kappa_tan=e/(A*A),rho=rho,
                   at_minimum=(3*e+de+e*b/A)/(A*(A+b)))


def generate(runs):
    summary=[]
    density=[]
    profile=[]
    meters=[]
    history=[]
    for (bit,n,mass,noise),rows in runs:
        def at(a):return min(rows,key=lambda r:abs(r['a']-a))
        r=at(.035)
        read=next(future(r,[3.77]))
        edge=rows[-1]
        # At the surface the true minimum is within 1e-4 of t=0.
        # Estimate its time by a Newton step from the minimum of x0.
        mid=next(future(edge,[0]))
        turn=-3*mid['A']**2*mid['P']/(9*LAM*mid['A']**3+4.5*edge['K']-6*initial(edge)[0][0]*mid['A'])
        low=next(future(edge,[turn]))
        summary.append(dict(bit=bit,n=n,mass=mass,noise=noise,dt=T/n/12,da=.000125/n,
            deficit=r['deficit'],signal=read['kappa_tan'],surface_time=turn,
            rho_min_radius=low['at_minimum'],edge_ratio=edge['J']/edge['deficit'] if mass else 0,
            match_error=edge['K']-K-2*mass,max_dK=max(abs(initial(p)[0][3]) for p in rows),
            max_c=max(p['delta_C'] for p in rows),max_deficit=max(p['deficit'] for p in rows)))
        if not bit and not noise and ((n==4 and mass==MASS) or mass<MASS):
            for point in future(edge,[i*4e-9 for i in range(-100,101)],256):
                density.append(dict(mass=mass,t=point['t'],rho=point['rho']))
        if n!=4 or noise:continue
        for j in range(249):
            row=rows[n*j]
            z=next(future(row,[3.77],64))
            profile.append(dict(bit=bit,a=row['a'],fraction=row['transmitted'],
                deficit=row['deficit'],delta_C=row['delta_C'],K=row['K'],G=row['G'],J=row['J'],
                kappa_tan=z['kappa_tan'],rho=z['rho']))
        for j in range(9):
            row=at(.034+.00025*j)
            for z in future(row,[3.74+i*.005 for i in range(15)]):
                meters.append(dict(bit=bit,a=row['a'],t=z['t'],kappa_tan=z['kappa_tan']))
        for a in (.035,.25,1.):
            row=at(a)
            for z in future(row,[row['t']+(4-row['t'])*i/200 for i in range(201)]):
                z.pop('at_minimum')
                history.append(dict(bit=bit,a=a,**z))
    for name,tab in [('pulse',summary),('pulse-profile',profile),
                     ('pulse-meter',meters),('pulse-history',history),('pulse-density',density)]:
        save(name+'.csv',tab)
    return summary


T=.001
if __name__=='__main__':
    for row in generate(launch()):
        print(*(row[k] for k in ('bit','n','mass','signal','rho_min_radius','match_error')))
