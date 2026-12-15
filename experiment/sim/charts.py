"""Offline numeric payload for the landing page. Rebuild after score.py refined."""
from score import np, out, calc, bound, read, compare, csv, json, Path
from math import sqrt, cos, sin, pi
def aslist(z):
    return np.round(z,9).tolist()
def curve(G):
    w=sqrt(G/2)
    lo,hi=0.,min(1,pi/(2*w))
    for _ in range(54):
        z=(lo+hi)/2
        if .5*cos(w*z)>w*(1-z/2)*sin(w*z):lo=z
        else:hi=z
    z=(lo+hi)/2
    return (z/2+sin(2*w*z)/(4*w)+cos(w*z)**2*(1-z)/3*(1+.5/(1-z/2)+.25/(1-z/2)**2))**(-.5)
def inverse(b):
    lo,hi=0.,500.
    for _ in range(55):
        g=(lo+hi)/2
        if curve(g)<b:lo=g
        else:hi=g
    return (lo+hi)/2
table=list(csv.DictReader(open('ray/inverse.csv')))
for row in table[:-1]:
    assert float(row['lower'])-1e-11<inverse(float(row['b']))<float(row['upper'])+1e-11
thresholds=[[i/1000,inverse(i/1000)] for i in range(1001,1309)]
with (out/'curve.csv').open('w') as f:
    f.write('b,Gcrit\n')
    for b,g in thresholds:f.write(f'{b:.3f},{g:.12f}\n')
raw=np.loadtxt(out/'probe.csv',delimiter=',',skiprows=1)
trace=raw[::8][:,[1,2,5,6]]
lab=np.loadtxt('lab/trajectories.csv',delimiter=',',skiprows=1)
doc=json.loads((out/'summary.json').read_text())
runs=[calc(read('main',n)) for n in (64,128,256)]
good,counts=compare(*runs)
assert counts==doc['gates']
fine=runs[-1]
overlap=json.loads((out/'overlap.json').read_text())
good[overlap['lost']]=False
assert good.sum()==overlap['matching']==35857
def load(path):
    tb=np.genfromtxt(out/path,delimiter=',',names=True)
    return calc({name:tb[name] for name in tb.dtype.names})
raw_t=load('target.csv')
ta=load('target-delta.csv')
assert np.all(ta['signs'])
sub=[{k:v[i::4] for k,v in ta.items()} for i in (1,2,3)]
accepted,grid=compare(*sub)
t=sub[-1]
assert accepted.all() and (t['gap']>0).all() and (t['strong']>0).all()
target=np.column_stack([t[k] for k in ['G0','x','G','b','cap','gap']])
delta={'gates':grid,'minimum_gap':float(t['gap'].min()),'min_record':int(t['gap'].argmin()),
       'worst_balance':float(t['balance'].max()),'worst_cu':float(t['cu'].max()),
       'worst_cv':float(t['cv'].max()),'original_worst_cv':float(raw_t['cv'][3::4].max()),
       'original_pass_cv':int((raw_t['cv'][3::4]<.002).sum()),
       'max_change_b':float(abs(raw_t['b'][3::4]-t['b']).max())}
(out/'target.json').write_text(json.dumps(delta,indent=2)+'\n')
print(delta)
assert len(trace)==513 and len(lab)==401 and counts[-1]==35860
# For each run, plot its own R2 limit, not the fixed x=1/2 curve.
xs=fine['cap'][good];ys=fine['b'][good]
dens,_,_=np.histogram2d(xs,ys,bins=[np.linspace(1,1.56,169),np.linspace(0,1.4,281)])
assert dens.sum()==good.sum()
packed=[[int(i),int(j),int(dens[i,j])] for i,j in zip(*np.where(dens))]
public=dict(trace=aslist(trace),curve=aslist(np.array(thresholds)),lab=aslist(lab[:,[0,1,3]]),
            target=aslist(target),density=packed,probe=doc['fine_hero'])
Path('../assets/measured.js').write_text('window.branchData='+json.dumps(public,separators=(',',':'))+';\n')
print('populated bins',len(packed),'accepted',int(dens.sum()))
