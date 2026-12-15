"""Synthetic end-to-end controls. No physical measurements. Run with Python 3."""
from itertools import product
import json
import math
import platform
from pathlib import Path
import random
from bench import schedule, analyse, SIGMA, N, LIMIT

if not __debug__:
    raise RuntimeError("Assertions required")
plan=json.loads(Path(__file__).with_name('summary.json').read_text())
seed=20261215
def synthetic(a,b):
    return [row+['1','.01','1','0',row[2],'2','1','0','0',str(a if row[2]=='0.60' else b)]
            for row in schedule(seed)]
ideal=[m['y2'] for m in plan['modes']]
assert analyse(synthetic(*ideal),seed)['decision']=='opposite signs'
for a,b in [(0,0),ideal[::-1],(LIMIT,-1),(1,-LIMIT),(.1,.1)]:
    assert analyse(synthetic(a,b),seed)['decision']=='inconclusive'
rows=synthetic(*ideal)
def reject(sample):
    try:
        analyse(sample,seed)
    except ValueError:
        return
    raise AssertionError("Invalid data accepted")
reject(rows[:-1])
reject(rows[::-1])
for i,value in [(3,'1.1'),(6,'-0.01'),(7,'0.5'),(8,'1.98'),(11,'.005'),(12,'nan'),(12,'')]:
    copy=[r.copy() for r in rows]
    copy[0][i]=value
    reject(copy)
# Direct integration of both ODEs by RK4, splitting precisely at the switch.
def flow(y,p,k,g,duration):
    h=duration/256
    def rhs(y,p):
        return p,-k*k*y-2*g*p
    for _ in range(256):
        a,b=rhs(y,p)
        c,d=rhs(y+h*a/2,p+h*b/2)
        e,f=rhs(y+h*c/2,p+h*d/2)
        u,v=rhs(y+h*e,p+h*f)
        y+=h*(a+2*c+2*e+u)/6
        p+=h*(b+2*d+2*f+v)/6
    return y,p
bounds=[]
for mode,sign in zip(plan['modes'],[1,-1]):
    values=[]
    for y,p,k,g,offset,Z in product([.995,1.005],[.008,.012],[.997,1.003],[0,.005],[-.009,.009],[1.995,2.005]):
        s=mode['release']+offset
        y,p=flow(y,p,k,g,s)
        final,_=flow(y,p,0,g,Z-s)
        values.append((sign*final-.004020025)*.99-.005)
    assert min(values)>mode['signed_margin']
    bounds.append(round(min(values),9))
# Exact Gaussian sample-mean law. The conservative common margin is used in both arms.
se=SIGMA/math.sqrt(N)
m=min(d['signed_margin'] for d in plan['modes'])
gaussian=lambda x: .5*math.erfc(-x/math.sqrt(2))
power=gaussian(m/se-2)**2
assert power>=plan['readout']['joint_pass_lower']
assert LIMIT==plan['readout']['signed_mean_threshold']
rng=random.Random(seed)
trials=200000
tests={}
for label,a,b in [('worst_common_margin',m,m),('one_zero',0,m),('both_zero',0,0)]:
    expected=gaussian(a/se-2)*gaussian(b/se-2)
    hits=0
    for _ in range(trials):
        y1,y2=rng.gauss(a,se),rng.gauss(b,se)
        hits+=int(min(y1,y2)>LIMIT)
    assert abs(hits-trials*expected)<6*math.sqrt(trials*expected*(1-expected))
    tests[label]=dict(accepted=hits,simulated=hits/trials,analytic=expected)
print(json.dumps(dict(status='synthetic only',python=platform.python_version(),seed=seed,
                      pairs=N,limit=LIMIT,corners_per_mode=len(values),rk4_steps_per_phase=256,
                      minimum_signed_margins=bounds,wrong_sign_or_boundary_controls=5,
                      invalid_files_rejected=9,draws_per_case=trials,tests=tests),indent=2))
