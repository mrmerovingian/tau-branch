"""Rational wave-margin and decoder checks with Gaussian quadrature control."""
from csv import DictReader
from fractions import Fraction as F
from math import exp,sqrt,pi
from pathlib import Path
import sys

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from analysis.outer_read import plus

q=F('.22')
m=F('.00042')
assert F('.95')/1024/F('.897')*(F(5,8)-q/(1-q)*(1+F('1e-16'))*F(3,4))>m
assert m/3==F('.00014')
with (ROOT/'data/outer-read.csv').open() as f:
    rows=list(DictReader(f))
assert len(rows)==121
for i,row in enumerate(rows):
    r=F(i,60)
    a=1+r*r
    w=1/a
    assert w*a==1 and w*a*a-1==r*r
    p=w+(1-w)/2
    assert (p>=F('.95'))==(i<=20)
    assert abs(float(row['robust'])-float(p))<2e-15
    assert abs(float(row['r'])-float(r))<2e-15
    assert abs(float(row['sigma_A'])-float(m*r))<1e-18
    assert abs(float(row['a_m'])-float(a))<2e-15
    # Independent composite Simpson integration.
    n=1200
    dx=(min(9,1/float(r)) if r else 9)/n
    norm=.5+sum((1 if j in [0,n] else 2+2*(j%2))*exp(-.5*(j*dx)**2) for j in range(n+1))*dx/(3*sqrt(2*pi))
    assert abs(float(row['normal'])-norm)<1e-11
    p0=0
    for j in range(-50,51):
        x=j*.05
        pv=plus(float(a)*x,1,float(r))
        assert 0<=pv<=1 and pv>=p0-1e-14
        assert 2*pv-1>=2*x-x*x-1e-14
        assert abs(pv+plus(-float(a)*x,1,float(r))-1)<1e-14
        p0=pv
print('Exterior averaged signal, minimax rule and 121 error levels verified.')
