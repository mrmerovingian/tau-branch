"""Reproduce from experiment/nonlinear. Default writes to an isolated directory.
With --export <new directory> save CSV and provenance in that directory.
"""
import argparse
import csv
from hashlib import sha256
import json
import os
from pathlib import Path
import platform
import subprocess
import tempfile
import time

HERE=Path(__file__).resolve().parent
BASE=HERE.parent/'stability'/'certificates.csv'
CASES=('half','endpoint','transition','weak','late')
LEVELS=(32,64,128,256,512,1024)

def read(path):
    with path.open() as fp:
        return list(csv.DictReader(fp))

def checksum(path):
    return sha256(path.read_bytes()).hexdigest()

def inputs():
    if checksum(BASE)!='e334962eedd57ee216b46148db125785dc8179e790a5a33e7cc427ea936eb930':
        raise ValueError('source data changed')
    if checksum(HERE/'protocol.md')!='845d24918b2ed9085ffabf0a0015cb2f823b58621c1beca6dd7d92b35c86d559':
        raise ValueError('plan changed')
    for x in read(BASE):
        if x['case'] not in CASES or int(x['n']) not in (6,7,8):
            continue
        def get(key):
            return float(x[key+'_lo'])
        data=[x['case'],x['n'],get('x'),get('G')/2,get('delta'),get('eps'),get('ell'),
              get('b'),get('K0'),get('I'),get('c'),get('ratio'),x['power']]
        yield ' '.join(map(str,data))+'\n'

def score(folder):
    runs=read(folder/'evolution.csv')
    exact=read(folder/'static.csv')
    if len(runs)!=90 or {(r['case'],int(r['n']),int(r['N'])) for r in runs}!={
            (s,n,N) for s in CASES for n in (6,7,8) for N in LEVELS}:
        raise ValueError('missing or duplicate runs')
    if [int(r['N']) for r in exact]!=list(LEVELS):
        raise ValueError('static control incomplete')
    spec={r['case']:r for r in read(HERE/'spectral.csv') if r['degree']=='18'}
    out={'static_max':max(abs(float(v)) for r in exact for k,v in r.items() if k!='N')}
    failures=[]
    if out['static_max']>1e-7:
        failures.append('static')
    def signs(r):
        return min(float(r[k])*sign for k,sign in [('K0',1),('K1',-1),('ru',-1),('Q',1)])>0
    levels=[]
    for N in LEVELS:
        group=[r for r in runs if int(r['N'])==N]
        item=dict(N=N,centre_signs=sum(map(signs,group)),
                  off_ru_positive=sum(float(r['off_ru'])>0 for r in group),
                  off_rv0_negative=sum(float(r['off_rv0'])<0 for r in group),
                  off_K_negative=sum(float(r['off_Kraw'])<0 for r in group),
                  ratio_error=max(abs(float(r['ratio'])/float(r['reference'])-1) for r in group))
        for k in ['Cu','Cv','b_error','G_error','step_error','balance','max_h']:
            item[k]=max(float(r[k]) for r in group)
        item['minimum_node_radius']=min(float(r['min_r_nodes']) for r in group)
        errors=[]
        for r in group:
            if r['case'] in ('half','endpoint') and int(r['n'])==6:
                for k in ('r','phi','h','ru','K','phiu'):
                    errors.append(abs(float(r['off_'+('Kraw' if k=='K' else k)])-float(spec[r['case']][k])))
        item['max_spectral_difference']=max(errors)
        levels.append(item)
        if N==1024:
            if item['centre_signs']!=15 or item['ratio_error']>0.01:
                failures.append('finest signs or ratio')
            failures.extend(k for k in ['Cu','Cv','G_error','balance','max_spectral_difference'] if item[k]>1e-7)
    out.update(levels=levels,flags=failures)
    return out

def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--export',type=Path)
    parser.add_argument('--check',action='store_true')
    args=parser.parse_args()
    if args.check:
        expected=json.loads((HERE/'results'/'summary.json').read_text())
        if score(HERE/'results')!=expected or expected['flags']:
            raise ValueError('stored score mismatch or flags')
        log=json.loads((HERE/'results'/'run.json').read_text())
        for path in (HERE/'lobatto.cpp',HERE/'protocol.md',HERE/'spectral.csv',BASE,HERE/'results'/'evolution.csv',HERE/'results'/'static.csv'):
            if checksum(path)!=log['sha256'][path.name]:
                raise ValueError(path.name)
        print('Stored nonlinear profiles, controls and comparison OK')
        return
    compiler=os.environ.get('CXX','clang++')
    flags=['-O3','-std=c++17','-ffp-contract=off','-Wall','-Wextra','-pedantic']
    with tempfile.TemporaryDirectory() as tmp:
        exe=Path(tmp)/'lobatto'
        subprocess.run([compiler,*flags,str(HERE/'lobatto.cpp'),'-o',str(exe)],check=True)
        folder=args.export or Path(tmp)/'out'
        folder.mkdir(exist_ok=False)
        start=time.monotonic()
        result=subprocess.run([str(exe)],input=''.join(inputs()),text=True,capture_output=True)
        elapsed=time.monotonic()-start
        (folder/'evolution.csv').write_text(result.stdout)
        (folder/'static.csv').write_text(result.stderr)
        result.check_returncode()
        paths=(HERE/'lobatto.cpp',HERE/'protocol.md',HERE/'spectral.csv',BASE,folder/'evolution.csv',folder/'static.csv')
        log=dict(compiler=subprocess.check_output([compiler,'--version'],text=True).splitlines()[0],
                 flags=flags,machine=platform.machine(),solver_seconds=elapsed,
                 sha256={p.name:checksum(p) for p in paths})
        (folder/'run.json').write_text(json.dumps(log,indent=2)+'\n')
        report=score(folder)
        (folder/'summary.json').write_text(json.dumps(report,indent=2)+'\n')
        print(json.dumps(report['levels'][-1],indent=2),report['flags'])
        if report['flags']:
            raise SystemExit(1)
if __name__=='__main__':
    main()
