"""A separate resolution study after the direct pulse. No perturbation data in the solver."""
import os
import tempfile
import subprocess
from pathlib import Path
from sky import execute, ROOT
from transit import save


def results(exe):
    for n in (2560,5120,10240):
        for eps in ((.02,.04,.08) if n==10240 else (.08,)):
            for word in (0,1):
                final=execute(exe,'B',n,eps,.6,1,word)[0][-1]
                assert abs(final['eta']-1.25)<1.e-13 and not final['reference']
                row=dict(n=n,epsilon=eps,bit=word,eta=final['eta'],tau=final['tau'],
                         phi=final['phi'],coefficient=final['phi']/eps**3,
                         angular=final['angular'],mixed=final['mixed'])
                print(n,eps,word,row['coefficient'],flush=True)
                yield row


if __name__=='__main__':
    with tempfile.TemporaryDirectory(prefix='tau-sky-late-') as directory:
        exe=Path(directory)/'sky'
        subprocess.run([os.getenv('CXX','c++'),'-std=c++17','-O3','-Wall','-Wextra',
                        str(ROOT/'analysis/sky.cpp'),'-o',str(exe)],check=True)
        save('sky-late.csv',list(results(exe)))
