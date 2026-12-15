"""Check the paper's comparison constants and the two numerical background tracks.

This does not validate empirical availability of the matter law or a finite signal size.
"""
import csv
from fractions import Fraction as F
from math import sqrt, sin, cos, isfinite, tanh, log
from pathlib import Path
from check_parent_bounds import sin as slow, tan
from check_writer_strip import diamond

ROOT=Path(__file__).resolve().parents[1]


def table(name):
    with (ROOT/'data'/(name+'.csv')).open() as f:
        return [{k:float(v) for k,v in row.items()} for row in csv.DictReader(f)]


def estimate():
    ell=F(1,512)
    h=ell/8
    qp,qf=diamond()
    assert qp<F('.128') and qf<F('.169')
    q=F('.297')
    assert (1-2*q)/(1-q)/4>F('.14')
    assert F('.14')/4==F('.035')>F('.03')
    assert F('1.4305e-8') < F('.03')*ell*h < F('1.4306e-8')
    assert 2*ell/F('.896')<F('.0044')
    assert F('1.073')-F('.0044')>F('1.068')>F('1.065')>F('1.063')>F('1.062')>F('1.061')
    assert F('1.073')+F('.0044')<F('1.08')
    assert F('1.18')-ell>F('1.175')
    assert F('1.18')+2*ell<F('1.19')
    assert F('1.18')+F('.002')*F('1.054')<F('1.183')
    assert F('1.18')-F('1.054')>F('.12')
    assert F('.717')-F('.60')>ell
    assert F('1.18')-h-F('.10')>F('1.07') and F('1.19')*tan(F('1.07'))[0]>1
    assert F('1.18')-h-F('.65')>F('.52') and F('3.5')*tan(F('.52'))[0]>1
    assert F('.25')*slow(F('.12'))[0]>4*h


def step(x):
    return .5*(1+tanh((x-.5)/(x*(1-x)))) if 0<x<1 else float(x>=1)


def verify():
    labels=table('writer')
    ray=table('writer-ray')
    wall=table('parent-layer')
    parent=table('parent')
    assert len(labels)==97 and len(ray)==976
    assert all(all(isfinite(v) for v in row.values()) for row in labels+ray)
    ri=parent[0]['r']
    M=wall[-1]['mass2']
    lo=wall[-1]['R']
    # Composite Simpson using the old table of the initial metric.
    xe=(lo-wall[0]['R'])/600*sum((1 if i in (0,200) else 2+2*(i%2))/p['Gamma']
                                  for i,p in enumerate(wall))
    def distance(r):
        def d(a):
            return sqrt(a*(a-M))+M*log(sqrt(a)+sqrt(a-M))
        return xe+d(r)-d(lo)
    # Integrate the outer null rays by the midpoint method, from the initial
    # graph all the way to the end of the pulse, without matching at nu=5.
    n=12000
    avg=sum((1-step((j+.5)/n))/(.15+.5*(j+.5)/n) for j in range(n))/(2*n)
    def gap(r):
        x=r/(10*M)
        v=x-.1*(log(.15/(x-.1))+avg)
        dt=(5.5-v)/n
        B=labels[0]['B']
        def rhs(t,X):
            return (1-(.1+(B-.1)*step(2*(t-5)))/X)/2
        for j in range(n):
            t=v+j*dt
            x+=dt*rhs(t+dt/2,x+dt*rhs(t,x)/2)
        return x-B
    assert abs(gap(1.065))<2e-6
    assert gap(1.062)<gap(1.063)<-.001 and gap(1.068)>.002
    for j,p in enumerate(labels):
        assert p['j']==j and abs(p['v']-1.18-(j/32-1)/512)<1e-13
        assert abs(p['a']-(p['v']-1.2)/ri)<1e-12
        assert abs(p['b']-distance(p['outside']))<2e-8
        assert p['xl']<p['a']<0<p['xe']<p['xh']<p['b']<p['xr']
        assert abs(p['x']-p['t']-p['a'])<1e-13 and abs(p['x']+p['t']-p['b'])<1e-13
        assert abs(p['crossX']-p['crossT']-p['a'])<1e-13
        assert abs(p['crossX']+p['crossT']-distance(1.065))<2e-8
        assert 0<p['crossT']<p['t'] and p['gap']>.005
        if j%16==0:assert abs(gap(p['outside'])-p['gap'])<2e-6
    for j,p in enumerate(ray):
        assert abs(p['eta']+p['xi']+.2-1.18+1/4096)<1.e-13
        assert p['xi']>.12 and p['r']>0
        assert abs(p['r']*p['R']-sin(p['xi']))<1e-12
        assert abs((p['minus']+p['plus'])/2-p['H']*sin(p['xi']))<1e-12
        assert abs((p['plus']-p['minus'])/2-p['r']*cos(p['xi']))<1e-12
        if j<len(parent):
            assert abs(p['r']-parent[j]['r'])+abs(p['H']-parent[j]['H'])<1e-10
        else:
            assert abs(p['H']**2+p['r']**2-.01*p['r']**6/3-table('parent-ends')[0]['Hinf']**2)<1e-11
    assert ray[0]['minus']<0<ray[0]['plus']
    assert ray[100]['plus']<0 and abs(ray[200]['H'])<1.e-12
    assert ray[650]['minus']>0 and ray[-1]['minus']>0
    print('writer OK · 97 paired null labels, 976 readout-ray samples, 2 constraints on the sign')


if __name__=='__main__':
    estimate()
    verify()
