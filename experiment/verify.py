"""Read-only check of the supplied tables. Python >=3.10, standard library."""
import csv, gzip, hashlib, json, math, os
from pathlib import Path
from collections import namedtuple

if not __debug__:
    raise RuntimeError("Checks require Python assertions")
os.chdir(Path(__file__).resolve().parent)
out=Path("results")
def doc(name):
    return json.loads((out/(name+".json")).read_text())
def check(path,digest,opener=open):
    with opener(path,"rb") as f:
        assert hashlib.sha256(f.read()).hexdigest()==digest,path
for label in ("pilot","main","refine"):
    log=doc(label)
    for source,digest in log["sources"].items():check(source,digest)
    for run in log["runs"]:
        path=out/run["file"]
        check(path,run["sha256"])
        check(path,run["csv_sha256"],gzip.open if path.suffix==".gz" else open)
        if "trace" in run:check(out/run["trace"],run["trace_sha256"])
cross=doc("cross")
for source,digest in cross["hashes"].items():check(Path("sim")/source,digest)
check(out/"cross512.csv.gz",cross["runs"][0]["csv_hash"],gzip.open)
direction=doc("direction")
for source,digest in direction["sources"].items():check(Path("sim")/source,digest)
for entry in direction["runs"]:
    check(out/(entry["name"]+str(entry["N"])+".csv.gz"),entry["csv_sha256"],gzip.open)
print("Source and data hashes match local run records.")

# Compute the envelope integral using the tangent's slope and a polynomial integral.
def margin(r):
    omega=math.sqrt(r.G/2)
    d=1-r.x
    lo,hi=0.,min(1.,math.pi/(2*omega))
    for _ in range(45):
        z=(lo+hi)/2
        if omega*math.tan(omega*z)*(1-d*z) < d: lo=z
        else: hi=z
    a=math.cos(omega*lo)
    slope=-omega*math.sin(omega*lo)
    w=1-lo
    area=lo/2+math.sin(2*omega*lo)/(4*omega)+w*(a*a+w*slope*(a+w*slope/3))
    assert r.b*r.b*area < min(1.,r.J), r
    return 1/math.sqrt(area)-r.b
def signs(r):
    return bool(r.ok) and r.K0>0 and r.K1<0 and r.ru<0
def qualifies(a,b,c):
    if not all(map(signs,(a,b,c))):return 0
    if (max(c.cu,c.cv)>=.002 or c.balance>=.001 or abs(c.G-c.Ggeom)>=.02*(1+c.G)):return 1
    if max(abs(c.x-b.x),abs(c.b-b.b))>=.001 or abs(c.G-b.G)>=.02*(1+c.G):return 2
    if any(abs(v)<=2*abs(v-t) for v,t in ((c.K0,b.K0),(c.K1,b.K1),(c.ru,b.ru))):return 3
    return 4
def rows(stem):
    with gzip.open(out/(stem+".csv.gz"),"rt") as f:
        data=csv.reader(f)
        Row=namedtuple("Row",next(data))
        for row in data: yield Row(*map(float,row))
def expanding_corner(i):
    # Recover only the first characteristic slopes from the documented draw sequence.
    mask=2**64-1
    state=20261215 ^ ((0x632be59bd9b4e019*(i+1))&mask)
    def pick(a,b):
        nonlocal state
        state=(state+0x9e3779b97f4a7c15)&mask
        z=((state^(state>>30))*0xbf58476d1ce4e5b9)&mask
        z=((z^(z>>27))*0x94d049bb133111eb)&mask
        return a+(b-a)*((z^(z>>31))>>11)*2**-53
    start=pick(.38,1.04)
    a=start*pick(.17,.94)
    excess=pick(-.15,.40)
    if i%4==3:
        for _ in range(4):pick(0,1)
        start,a,excess=pick(.47,.84),pick(.048,.18),pick(.001,.09)
    return start>a and 1-(a*a+a*start+start*start)/3+excess>0

gates=[0]*4
kept=large=expanding=0
lost=[]
best=(math.inf,None)
series=[rows(stem) for stem in ("main64","main128","main256","cross512")]
for i,(a,b,c,h) in enumerate(zip(*series,strict=True)):
    assert a.id==b.id==c.id==h.id==i
    n=qualifies(a,b,c)
    for j in range(n):gates[j]+=1
    if n<4:continue
    if not signs(h):
        lost.append(i)
        continue
    kept+=1
    expanding+=expanding_corner(i)
    large+=c.b>1
    best=min(best,(margin(c),i))
    margin(h)
assert i==99999 and gates==doc("summary")["gates"]
assert lost==doc("overlap")["lost"] and kept==35857 and large==1607
assert best[1]==92415 and abs(best[0]-.02911113680626687)<1e-11
print("gates",gates,"lost",lost,"kept",kept,"b>1",large,"initial anti-trapping",expanding,"nearest",best)
assert expanding==kept
for name in ("above","direction"):
    selected=[]
    for a,b,c in zip(*(rows(name+str(n)) for n in (128,256,512)),strict=True):
        assert a.id==b.id==c.id
        if qualifies(a,b,c)<4:continue
        assert abs(c.s0)>2*abs(c.s0-b.s0)
        assert (c.s0<0)==(name=="direction") and (c.b>=1)==(name=="above")
        assert c.s0>(3*c.b-math.sqrt(12-3*c.b*c.b))/2
        selected.append(c.b)
    assert len(selected)==direction[name]["gates"][-1]
    assert abs(max(selected)-direction[name]["max_b"])<1e-12
    print(name,len(selected),"maximum b",max(selected))
with (out/"target-delta.csv").open() as f:
    data=csv.reader(f)
    Row=namedtuple("Row",next(data))
    cases=[Row(*map(float,line)) for line in data]
assert len(cases)==120
for j in range(30):
    a,b,c,d=cases[j*4:j*4+4]
    assert a.id==b.id==c.id==d.id==j and qualifies(b,c,d)==4
gap=min(margin(v) for v in cases[3::4])
assert abs(gap-doc("target")["minimum_gap"])<1e-12
prefix="window.branchData="
payload=Path("../assets/measured.js").read_text().strip()
assert payload.startswith(prefix)
chart=json.loads(payload[len(prefix):].rstrip(";"))
assert sum(r[-1] for r in chart["density"])==kept
for table,key,columns,stride in [(out/"probe.csv","trace",(1,2,5,6),8),
        (Path("lab/trajectories.csv"),"lab",(0,1,3),1),(out/"curve.csv","curve",(0,1),1)]:
    with table.open() as f:raw=list(csv.reader(f))[1::stride]
    for original,point in zip(raw,chart[key],strict=True):
        assert all(abs(float(original[k])-v)<5.02e-10 for k,v in zip(columns,point,strict=True))
assert len(chart["target"])==30
for original,point in zip(cases[3::4],chart["target"],strict=True):
    assert abs(original.b-point[3])<5.02e-10 and abs(margin(original)-point[5])<5.02e-10
print("30 designed profiles, minimum gap",gap,"and chart data OK")
