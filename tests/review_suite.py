from pathlib import Path
import os,sys,subprocess,concurrent.futures
os.chdir(Path(__file__).resolve().parents[1])
names=['tests/check_mass_threshold.py','tests/check_affine.py','tests/check_neck.py','tests/check_tension.py','tests/check_reach.py','tests/check_phase_symbol.py','tests/check_phase_trace.py','tests/check_peers_forced.py','tests/check_cosmic_boundary.py','tests/check_peers_image.py','tests/check_quantum.py','tests/check_early_neck.py','tests/check_stability.py','tests/check_focusing.py','tests/check_einstein_frame.py']+[str(p) for p in sorted(Path('conformal-phases/tests').glob('check_*.py'))]
def run(n):
 f=Path(n)
 proc=subprocess.run([sys.executable,'-B',str(Path('tests')/f.name)],cwd=f.parent.parent,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True)
 print(n,proc.returncode,proc.stdout[-280:],flush=True)
 return proc.returncode
with concurrent.futures.ThreadPoolExecutor(4) as pool: sys.exit(any(list(pool.map(run,names))))
