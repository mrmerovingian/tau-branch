"""Build the solver in a temporary directory. Run from the repository root."""
import csv
import math
import os
import subprocess
import tempfile
from bisect import bisect_left
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT/'data'
AMP = 1e-6
N = 128
TIMES = (.031024, .05)
FLOWS = sorted({i/100 for i in range(0, 109, 4)} | {.1, .5, .9, 1.05, 1.06, 1.07})
DURATIONS = (.08, .04)


def integrate(rows):
    h = .08/(len(rows)-1)
    f = [r['clock_rate'] for r in rows]
    rows[0]['time'] = 0.
    for j in range(2, len(rows), 2):
        a, b, c = f[j-2:j+1]
        t = rows[j-2]['time']
        rows[j-1]['time'] = t+h*(5*a+8*b-c)/12
        rows[j]['time'] = t+h*(a+4*b+c)/3


def value(rows, time, key='psi4'):
    times = [r['time'] for r in rows]
    assert times[0] <= time <= times[-1]
    start = max(0, min(len(times)-6, bisect_left(times, time)-3))
    sel = rows[start:start+6]
    return sum(r[key]*math.prod((time-b['time'])/(r['time']-b['time'])
                                for b in sel if b is not r) for r in sel)


def simulate(program, dose, duration, n=N, amplitude=AMP, width=.06):
    args = [program, str(n), str(amplitude), str(dose), str(width),
            str(round(1.60-duration, 5)), '4.04']
    table = subprocess.run(args, capture_output=True, text=True)
    if table.returncode != 0:
        raise ValueError((args, table.stderr))
    rows = [{k:float(v) for k,v in r.items()} for r in csv.DictReader(table.stdout.splitlines())]
    assert len(rows) == n+1
    for r in rows:
        if not (all(math.isfinite(x) for x in r.values()) and r['clock_rate'] > 0
                and r['F4'] > 0 and r['min_rV'] > 0 and r['min_H'] >= 0 and r['B_min'] > 0
                and 1.6 < r['Vexit'] < r['V4'] < 4.04):
            raise ValueError(('No regular measurement', args, r))
    integrate(rows)
    return rows


def summary(rows, dose, duration):
    n = len(rows)-1
    r = rows[n//2]
    return dict(duration=duration, dose=dose, N=n, mass_front=rows[0]['M_ext'],
                r_exit=r['r_exit'], H_mid=r['H_mid'], t_center=r['time'],
                Y_center=r['psi4']/AMP, Y_early=value(rows,TIMES[0])/AMP,
                Y_late=value(rows,TIMES[1])/AMP, min_F4=min(z['F4'] for z in rows),
                min_rV=min(z['min_rV'] for z in rows),
                max_CU=max(z['max_CU'] for z in rows), max_CV=max(z['max_CV'] for z in rows))


def pair(program, dose, duration, n=N):
    pos = simulate(program,dose,duration,n)
    neg = simulate(program,dose,duration,n,-AMP)
    for a,b in zip(pos,neg):
        assert a['psi4'] == -b['psi4'] and a['psi_mid'] == -b['psi_mid']
        assert all(a[k] == b[k] for k in a if k not in ('psi4','psi_mid'))
    trace = [dict(duration=duration, dose=dose, U=a['U'], time=a['time'],
                  Y1=a['psi4']/AMP, Y0=b['psi4']/AMP) for a,b in zip(pos,neg)]
    return summary(pos,dose,duration), trace


def control(program, dose, duration, n, width):
    pos = simulate(program,dose,duration,n,width=width)
    off = simulate(program,dose,duration,n,0.,width)
    loud = simulate(program,dose,duration,n,10*AMP,width)
    assert all(z['psi4']==0 and z['psi_mid']==0 for z in off)
    m = n//2
    return dict(summary(pos,dose,duration), width=width,
                dr_mid=pos[m]['r_mid']-off[m]['r_mid'],
                dr_mid_10x=loud[m]['r_mid']-off[m]['r_mid'],
                dH_mid=pos[m]['H_mid']-off[m]['H_mid'],
                mass_drift_off=max(abs(r['M_ext']-off[0]['M_ext']) for r in off))


def write(name, rows):
    with (DATA/name).open('w',encoding='utf-8',newline='') as f:
        output = csv.DictWriter(f,list(rows[0]),lineterminator='\n')
        output.writeheader()
        for row in rows:
            output.writerow({k:format(v,'.13g') for k,v in row.items()})


def main():
    with tempfile.TemporaryDirectory(prefix='tau-') as build:
        program = Path(build)/'evolve'
        subprocess.run([os.environ.get('CXX','c++'),'-O3','-std=c++17',
                        ROOT/'analysis/coupled.cpp','-o',program],check=True)
        with ThreadPoolExecutor(max_workers=4) as pool:
            runs = list(pool.map(lambda p:pair(program,*p),
                                 [(q,l) for l in DURATIONS for q in FLOWS]))
            checks = list(pool.map(lambda p:control(program,*p),
                [(q,l,n,.06) for q,l in [(0,.08),(.5,.08),(1.08,.08),(1.08,.04)]
                 for n in (64,128,256)]
                + [(q,.08,128,w) for q in (0,1.08) for w in (.03,.09)]))
    write('coupled.csv',[s for s,_ in runs])
    write('coupled-wave.csv',[r for _,trace in runs for r in trace])
    write('coupled-checks.csv',checks)
    for key in ('Y_early','Y_late'):
        vals = [s[key] for s,_ in runs]
        print(key, min(vals),max(vals),sum(x>.4 for x in vals),'/',len(vals))


if __name__=='__main__':
    main()
