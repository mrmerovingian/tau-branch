"""Build a compact diagram from the control data using only the standard library."""
from pathlib import Path
import gzip, csv, json, math, os
from collections import Counter, namedtuple
os.chdir(Path(__file__).resolve().parents[1])
base=Path('results')
report=json.loads((base/'direction.json').read_text())
def records(name,n):
    with gzip.open(base/f'{name}{n}.csv.gz','rt') as f:
        data=csv.reader(f)
        Row=namedtuple('Row',next(data))
        for row in data:yield Row(*map(float,row))
def qualifies(a,b,c):
    if not all(v.ok and v.K0>0 and v.K1<0 and v.ru<0 for v in (a,b,c)):return False
    if max(c.cu,c.cv)>=.002 or c.balance>=.001 or abs(c.G-c.Ggeom)>=.02*(1+c.G):return False
    if max(abs(c.x-b.x),abs(c.b-b.b))>=.001 or abs(c.G-b.G)>=.02*(1+c.G):return False
    return all(abs(v)>2*abs(v-t) for v,t in ((c.K0,b.K0),(c.K1,b.K1),(c.ru,b.ru)))
parts=['<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 450 290" fill="none" font-family="monospace" font-size="12">',
       '<path fill="#ed6f7824" d="M43 19H159V64H43Z"/>',
       '<path d="M43 19V254H427 M43 159H427" stroke="#545858" stroke-width=".7"/>',
       '<path d="M43 64H427 M159 19V254" stroke="#c6ccca" stroke-dasharray="4 4"/>']
for name,color in [('above','#c3a8ff'),('direction','#99f1c8')]:
    counts=Counter()
    for a,b,c in zip(*(records(name,n) for n in (128,256,512)),strict=True):
        assert a.id==b.id==c.id
        if not qualifies(a,b,c):continue
        assert abs(c.s0)>2*abs(c.s0-b.s0) and (c.s0<0)==(name=='direction')
        assert c.s0>(3*c.b-math.sqrt(12-3*c.b*c.b))/2 and (c.b>=1)==(name=='above')
        x,y=159+378*c.s0,254-190*c.b
        assert 43<x<427 and 19<y<254
        counts[(round(x/2)*2,round(y/2)*2)]+=1
    assert sum(counts.values())==report[name]['gates'][-1]
    parts.append(f'<g fill="{color}">')
    for (x,y),n in sorted(counts.items()):
        parts.append(f'<circle cx="{x}" cy="{y}" r="1.35" fill-opacity="{min(.98,.35+math.log(n)*.22):.2f}"/>')
    parts.append('</g>')
parts.append('<g fill="#cfd4d1" text-anchor="middle"><text x="24" y="18">b</text><text x="24" y="68">1</text><text x="24" y="163">½</text><text x="24" y="258">0</text><text x="83" y="274">−0.2</text><text x="159" y="274">0</text><text x="235" y="274">0.2</text><text x="310" y="274">0.4</text><text x="386" y="274">0.6</text><text x="430" y="274">s₀</text></g></svg>')
Path('../assets/directions.svg').write_text('\n'.join(parts)+'\n')
