"""Read-only verification of the referee record. Run from anywhere with Python >=3.10."""
import io,csv,json,math,gzip,sys,zipfile,hashlib,subprocess,os
from pathlib import Path
from fractions import Fraction as Q
from math import factorial as fac
ROOT=Path(__file__).resolve().parent
os.chdir(ROOT)
if not __debug__:sys.exit('Assertions required')
def doc(k):return json.loads(Path('reports/'+k+'.json').read_text())
def check(data,h):assert hashlib.sha256(data).hexdigest()==h
log=doc('run')
for name,h in log['hashes'].items():check(Path(name).read_bytes(),h)
stats=doc('result');res=doc('resolution');last=doc('last')
for name,h in res['hashes'].items():check(Path('code',name).read_bytes(),h)
for file,h in [('code/last.py',last['code']),('reports/last.csv',last['sha']),('reports/refinements.csv',res['sha'])]:
    check(Path(file).read_bytes(),h)
for code,output in [('branch-tau-opponent-r2.py','inverse'),('branch-tau-alias.py','alias')]:
    actual=subprocess.check_output([sys.executable,'-B','code/'+code],text=True)
    reference=Path('reports/'+output+'.txt').read_text()
    if output=='inverse':assert actual==reference
    else:assert actual.splitlines()[0]==reference.splitlines()[0]
# Three rational controls. Short support argument and the A3/R3 separation.
assert (Q(6,5)*(1-Q(3,40)))**2==Q(12321,10000)>1
assert Q(36,25)<Q(12,7) and Q(36,25)*Q(6301,8640)>1
# Dropping positive past extension: f=cos(z)+.001 sin(z), b=1.17, G=2.
# Alternating Taylor series with rational terms on [0,2].
def series(x,offset,n):
    return sum(Q((-1)**k*x**(2*k+offset),fac(2*k+offset)) for k in range(n+1))
e=Q(1,1000)
J_upper=Q(117,100)**2*((1+e*e)/2+(1-e*e)*series(2,1,10)/4+e)
assert J_upper<1 and series(1,0,10)+e < (1-e)*series(1,1,9)
assert Q(117,100)>Q(116624192604734,10**14)
print("Inverse intervals, aliasing and rational controls OK. J upper bound",float(J_upper))
# Reassess all marked IDs with a scalar integral in a different representation.
def margins(v):
    x,G,b,J=[float(v[k]) for k in ['x','G','b','J']]
    o=math.sqrt(G/2);lo=0.;hi=min(1,math.pi/(2*o))
    for _ in range(53):
        z=(lo+hi)/2
        if (1-x)*math.cos(o*z) > o*(1-(1-x)*z)*math.sin(o*z):lo=z
        else:hi=z
    y=math.cos(o*lo)
    z1=y*x/(1-(1-x)*lo)
    I=lo/2+math.sin(2*o*lo)/(4*o)+(1-lo)*(y*y+y*z1+z1*z1)/3
    return 1/math.sqrt(I)-b,J-b*b*I
def rows(file):
    with Path('reports',file+'.csv').open() as f:return list(csv.DictReader(f))
ids={int(float(r['id'])) for r in rows('flags')}
assert len(ids)==90
seen=set()
for a in rows('refinements')+rows('last'):
    if int(a['N'])<1024:continue
    assert float(a['K0'])>0>float(a['K1']) and float(a['ru'])<0
    assert min(margins(a))>0 and float(a['J'])<1
    if int(a['N'])==6176:seen.add(int(a['id']))
assert ids<seen and len(seen)==92
assert {int(v['id']) for v in rows('last')}==set(last['ids']) and last['gates']==[5]*4
assert sum(int(v['kept']) for v in rows('blocks'))==stats['final']['inputs']==42147
print('90 flagged cases plus two controls and five further refinements OK')
archive=ROOT.parents[1]/'stress-data.zip'
if archive.is_file() or Path('raw').is_dir():
    z=zipfile.ZipFile(archive) if archive.is_file() else None
    count=0
    for b in log['runs']:
        path=Path('raw',b['file'])
        data=gzip.decompress(z.read(path.as_posix()) if z else path.read_bytes())
        check(data,b['csv_sha256']);count+=data.count(b'\n')-1
    if z:z.close()
    assert count==4*stats['cases']
    print(count,'rows match log')
else:print("Optional raw supplement not present. Hash check of raw grids skipped.")
