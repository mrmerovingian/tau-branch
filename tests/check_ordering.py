"""Reconstruct medians and exhaustively minimise over subsets by last vertex."""
from csv import DictReader
from fractions import Fraction as F
from pathlib import Path
from collections import defaultdict
from statistics import median

ROOT=Path(__file__).resolve().parents[1]/'data'


def read(key):
    with (ROOT/(key+'.csv')).open() as f:
        return list(DictReader(f))


def check():
    data=defaultdict(lambda:defaultdict(dict))
    visits=read('infrared')
    days=read('epochs-days')
    for v in visits:
        name,j=v['name'],int(v['visit'])
        for width in (5,10,20,35,60):
            for k in (0,1,2):
                line={}
                for band in ('g','r'):
                    p=[(r['mag'],r['err']) for r in days if r['name']==name and r['band']==band
                       and abs(F(r['mjd'])-F(v['mjd']))<=width]
                    y=sorted(F(s) for s,err in p if s)
                    if len(y)<3 or 2*len(y)<=len(p):
                        continue
                    rank=[(len(p)-1)//2,len(p)//2]
                    bounds=[]
                    for sign,shift in ((-1,len(p)-len(y)),(1,0)):
                        z=sorted(F(s)+sign*k*F(err) for s,err in p if s)
                        bounds.append(sum(z[i-shift] for i in rank)/2)
                    line[band]=bounds+[median(y),len(y),len(p)]
                if line:
                    for b in ('1','2'):
                        line['W'+b]=[F(v[key+b]) for key in ('lo','hi','w')]+[int(v['n']),int(v['total'])]
                    data[name,width,k][j]=line
    samples=read('ordering-samples')
    assert len(samples)==sum(len(s) for t in data.values() for s in t.values())==1290
    assert len({(s['name'],s['width'],s['k'],s['visit'],s['band']) for s in samples})==len(samples)
    for s in samples:
        mid=data[s['name'],int(s['width']),int(s['k'])][int(s['visit'])][s['band']]
        assert mid==[F(s[k]) for k in ('lo','hi','mag','n','total')]
    tests=read('ordering')
    assert len(tests)==120
    assert len({(r['name'],r['width'],r['k'],r['mode']) for r in tests})==len(tests)
    for row in tests:
        lines=data[row['name'],int(row['width']),int(row['k'])]
        bands={'all':['g','r','W1','W2'],'optical':['g','r'],'ir':['W1','W2'],'g1':['g','W1']}[row['mode']]
        keys=list(lines)
        n=len(keys)
        assert n==int(row['n'])
        # If i precedes j, the lower endpoint for i cannot exceed j's upper one.
        gaps=[[max([0]+[(a[k][0]-b[k][1])/2 for k in bands if k in a and k in b])
              for b in lines.values()] for a in lines.values()]
        levels=sorted(set(z for line in gaps for z in line))
        worst=[[0]*(1<<n) for _ in range(n)]
        ranks=[[levels.index(z) for z in line] for line in gaps]
        best=[0]*(1<<n)
        costs=[0]*(n+1)
        for mask in range(1,1<<n):
            bit=mask & -mask
            i=bit.bit_length()-1
            for j in range(n):
                worst[j][mask]=max(worst[j][mask^bit],ranks[i][j])
            best[mask]=min(max(best[mask^(1<<j)],worst[j][mask]) for j in range(n) if (mask>>j)&1)
            size=bin(mask).count('1')
            if mask==(1<<size)-1 or best[mask]<costs[size]:
                costs[size]=best[mask]
        e=F(row['e'])
        assert levels[best[-1]]==e
        for b in (0,2,5,10):
            assert int(row['drop'+str(b)])==n-max(i for i,c in enumerate(costs) if levels[c]<=F(b,100))
        order=list(map(int,row['order'].split('|')))
        assert sorted(order)==sorted(keys)
        for k in bands:
            value=F(-100)
            for j in order:
                if k in lines[j]:
                    lo,hi=lines[j][k][:2]
                    value=max(value,lo-e)
                    assert value<=hi+e
        if e:
            path=list(map(int,row['cycle'].split('|')))
            links=row['links'].split('|')
            assert len(path)==len(links)>=2
            assert min((lines[j][k][0]-lines[i][k][1])/2
                       for i,j,k in zip(path,path[1:]+path[:1],links))==e
    print('Checked 1290 intervals, 120 thresholds, 480 outlier counts by subset DP.')


if __name__=='__main__':
    check()
