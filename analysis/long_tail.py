"""Long weak-field runs on the original fixed geometry; no weak continuation."""
import tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from nonlinear import EPS, compile_solver, source
from scatter import at, fit, propagate
from transit import save

def main():
    with tempfile.TemporaryDirectory(prefix='tau-tail-') as folder:
        tmp=Path(folder)
        exe=compile_solver(tmp,'scatter')
        for model in EPS:
            source(tmp/model,model)
        def run(job):
            model,h=job
            history=propagate(exe,tmp/model,h,1,10100)
            rows=[]
            for v in range(1000,10001,100):
                _,outer,_,_,inner=at(history,v)
                rows.append(dict(model=model,h=h,v=v,outer=outer*EPS[model],
                    inner_v=inner*EPS[model],ratio=inner/outer,
                    p_outer=fit(history,1,4*v//5,v),p_inner=fit(history,4,4*v//5,v)))
            print(rows[-1],flush=True)
            return rows
        with ThreadPoolExecutor(3) as pool:
            results=list(pool.map(run,[(m,h) for h in (.2,.1,.05) for m in EPS]))
    save('long-tail.csv',[r for rows in results for r in rows])


if __name__=='__main__':
    main()
