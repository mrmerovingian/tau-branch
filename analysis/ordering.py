"""Common monotone response of g, r, W1, W2 to one instantaneous state."""
from csv import DictReader,DictWriter
from decimal import Decimal as D
from pathlib import Path
from statistics import median

ROOT = Path(__file__).resolve().parents[1]/'data'
BANDS = ('g','r','W1','W2')
WIDTHS = (5,10,20,35,60)
NAMES = ('J1028+2351','J1053+3024')


def read(name):
    with (ROOT/(name+'.csv')).open() as fp:
        return list(DictReader(fp))


def write(name,rows):
    with (ROOT/(name+'.csv')).open('w',newline='') as fp:
        w=DictWriter(fp,fieldnames=rows[0].keys(),lineterminator='\n')
        w.writeheader()
        w.writerows(rows)


def windows(days,visits,name,width,k=0):
    points={}
    for row in visits:
        if row['name']!=name:
            continue
        center=D(row['mjd'])
        values={}
        for band in BANDS[:2]:
            sel=[(d['mag'],d['err']) for d in days if d['name']==name and d['band']==band
                 and abs(D(d['mjd'])-center)<=width]
            obs=[D(z) for z,_ in sel if z]
            n,m=len(obs),len(sel)-len(obs)
            if n>=3 and m<n:
                limits=[median([D(z)+sign*k*D(err) for z,err in sel if z]+[sign*D('Infinity')]*m)
                        for sign in (-1,1)]
                values[band]=(*limits,median(obs),n,n+m)
        if not values:
            continue
        for i in ('1','2'):
            values['W'+i]=(D(row['lo'+i]),D(row['hi'+i]),D(row['w'+i]),int(row['n']),int(row['total']))
        points[int(row['visit'])]=values
    return points


def solve(points,bands):
    nodes=list(points)
    edge={}
    for i in nodes:
        for j in nodes:
            if i==j:
                continue
            gap,band=max(((points[j][k][0]-points[i][k][1],k) for k in bands
                          if k in points[i] and k in points[j]),default=(D(0),''))
            if gap>0:
                edge[i,j]=(gap/2,band)
    # Strongest directed cycle. Process edges from largest gap down.
    def sort(e,subset):
        remain=dict.fromkeys(subset)
        result=[]
        while remain:
            incoming={j:i for (i,j),(v,k) in edge.items() if v>e and i in remain and j in remain}
            root=next((i for i in remain if i not in incoming),None)
            if root is None:
                path=[]
                i=next(iter(remain))
                while i not in path:
                    path.append(i)
                    i=incoming[i]
                return [],path[path.index(i):][::-1]
            result.append(root)
            del remain[root]
        return result,[]
    e=D(0)
    cycle=[]
    while True:
        order,path=sort(e,nodes)
        if order:
            break
        cycle=path
        e=min(edge[i,j][0] for i,j in zip(path,path[1:]+path[:1]))
    # Exact maximum number of visits whose remaining graph is acyclic.
    def retain(limit):
        memo={}
        def visit(s):
            if s not in memo:
                seq,path=sort(limit,s)
                memo[s]=seq if not path else max((visit(tuple(i for i in s if i!=v))
                                                  for v in path),key=len)
            return memo[s]
        return visit(tuple(nodes))
    row=dict(n=len(nodes),e=e,order='|'.join(map(str,order)),cycle='|'.join(map(str,cycle)),
             links='|'.join(edge[i,j][1] for i,j in zip(cycle,cycle[1:]+cycle[:1])))
    for budget in (0,2,5,10):
        row['drop'+str(budget)]=len(nodes)-len(retain(D(budget)/100))
    return row


def results():
    days,visits=read('epochs-days'),read('infrared')
    samples=[]
    certs=[]
    for name in NAMES:
        for width in WIDTHS:
            for k in (0,1,2):
                p=windows(days,visits,name,width,k)
                for j,values in p.items():
                    for b,(lo,hi,m,n,total) in values.items():
                        samples.append(dict(name=name,width=width,k=k,visit=j,band=b,lo=lo,hi=hi,mag=m,n=n,total=total))
                for mode,bands in [('all',BANDS),('optical',BANDS[:2]),('ir',BANDS[2:]),('g1',('g','W1'))]:
                    certs.append(dict(name=name,width=width,k=k,mode=mode,**solve(p,bands)))
    return samples,certs


if __name__=='__main__':
    rows,bounds=results()
    write('ordering-samples',rows)
    write('ordering',bounds)
    print(len(rows),len(bounds))
