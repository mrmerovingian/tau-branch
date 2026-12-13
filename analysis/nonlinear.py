"""Double-null evolution on characteristic data from the 0.10 surface trace."""
import csv
import math
import os
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import subprocess
import tempfile

from transit import ROOT, DATA, save

END = 2800
EPS = {'directed': 1e-18, 'sheet': 1e-6}
FIELDS = 'U v phi chi_u chi_v F r delta_R delta_sigma R_u R_v Z m_E m_J log_W P_u P_v'.split()
ERRORS = 'balance C_u C_v late_u late_v'.split()


def compile_solver(tmp, name):
    exe = tmp / name
    subprocess.run([os.environ.get('CXX', 'c++'), '-O3', '-std=c++17',
                    ROOT / 'analysis' / (name + '.cpp'), '-o', exe], check=True)
    return exe


def source(path, model):
    with (DATA/'scatter-source.csv').open() as f, path.open('w') as out:
        for r in csv.DictReader(f):
            if int(r['N']) != 1600:
                continue
            eta = float(r['eta'])
            z = (eta+1)/.04
            w = float(r['psi'])/EPS[model] if model == 'directed' else (
                -math.exp(1-1/(1-z*z)) if abs(z) < 1 else 0.)
            print(eta, w, file=out)


def characteristic(task):
    tmp, model, width, step = task
    cmd = [tmp/'scatter', str(step), str(END), tmp/model, '1', '640', str(width)]
    data = subprocess.check_output(cmd, text=True)
    assert len(data.splitlines()) == 2+round((width+END)/step)
    return (model, width, step), data


def restrict(data, step, h):
    # Sum the small increments instead of subtracting endpoint values.
    factor = round(h/step)
    if factor == 1:
        return data
    a = list(map(float, data.split()))
    end = round(END/step)+1
    inc = [math.fsum(a[i:i+factor]) for i in range(1, end, factor)]
    return '\n'.join(map(str, [a[0], *inc, *a[end::factor]]))+'\n'


def evolution(exe, data, h, width, eps, sign):
    job = subprocess.run([exe, str(h), str(width), str(END), str(eps), str(sign)],
                         input=data, text=True, capture_output=True, check=True)
    errors = dict(zip(ERRORS, map(float, job.stderr.split()), strict=True))
    path = [dict(zip(FIELDS, map(float, line.split()), strict=True))
            for line in job.stdout.splitlines()]
    if not all(math.isfinite(v) for row in path+[errors] for v in row.values()):
        raise ArithmeticError('nonfinite solution')
    return errors, path


def slope(path, field, loglog):
    x, y = [], []
    for p in path:
        if p['v'] >= 2000:
            x.append(math.log(p['v']) if loglog else p['v'])
            y.append(-math.log(abs(p[field])) if loglog else p[field])
    mx, my = sum(x)/len(x), sum(y)/len(y)
    return sum((a-mx)*(b-my) for a,b in zip(x,y))/sum((a-mx)**2 for a in x)


def main():
    with tempfile.TemporaryDirectory(prefix='tau-nonlinear-') as temp:
        tmp = Path(temp)
        compile_solver(tmp, 'scatter')
        exe = compile_solver(tmp, 'nonlinear')
        initial, jobs = [], []
        for model, eps in EPS.items():
            source(tmp/model, model)
            for width, step in [(32,.1), (64,.1), (96,.1), (64,.05)]:
                initial.append((tmp, model, width, step))
                jobs.append((model, width, step, step, eps, 1))
            jobs.extend((model, 64, .05, h, eps, 1) for h in (.2, .1))
            jobs.append((model, 64, .05, .05, eps, -1))
        jobs.extend([('directed',64,.05,.05,1e-18,0),
                     ('directed',64,.05,.05,.01,1)])
        with ThreadPoolExecutor(max_workers=3) as pool:
            edges = dict(pool.map(characteristic, initial))

            def solve(job):
                model, width, step, h, eps, sign = job
                data = restrict(edges[model, width, step], step, h)
                err, rows = evolution(exe, data, h, width, eps, sign)
                name = model if sign else 'blank'
                if eps == .01:
                    name = 'stress'
                chart = [dict(model=name, U=p['U'], v=p['v'], psi=p['phi']*p['r'])
                         for p in rows if p['v']<=200 and p['U']>=-60] if (
                         h==.05 and name in EPS and sign>0) else []
                rows = [p for p in rows if p['U'] in (0,-16,-32) and p['v']%10==0]
                ray = [p for p in rows if p['U'] == 0]
                summary = dict(model=name, L=width, h_edge=step, h=h, eps=eps, sign=sign,
                               **err, p_v=slope(ray,'chi_v',True) if sign else None,
                               slope_W=slope(ray,'log_W',False), **ray[-1])
                print(name, width, step, h, sign, 'log W', round(summary['log_W'],5),
                      'balance', format(err['balance'],'.4g'), flush=True)
                return summary, rows, chart

            results = list(pool.map(solve, jobs))
    reference = {}
    for s, rows, _ in results:
        if s['h'] == .05 and s['sign'] >= 0:
            reference[s['model']] = rows
        if s['sign'] < 0:
            for a,b in zip(reference[s['model']], rows, strict=True):
                for field in FIELDS:
                    assert a[field] == (-b[field] if field in ('phi','chi_u','chi_v') else b[field])
    save('nonlinear.csv', [s for s,_,_ in results])
    save('nonlinear-map.csv', [p for _,_,grid in results for p in grid])
    save('nonlinear-paths.csv', [dict(model=m, **p) for m, rows in reference.items() for p in rows])


if __name__ == '__main__':
    main()
