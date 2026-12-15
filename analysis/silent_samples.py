"""Build the offline display dataset from the numerical tables."""
import csv
import json
from math import fsum, pi, sin, sqrt
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def table(name):
    with (ROOT/'data'/('silent-'+name+'.csv')).open() as file:
        return [[float(x) for x in row.values()] for row in csv.DictReader(file)]


def trial(theta):
    # The same dimensionless track at each theta, x=theta+2(4-y).
    n=512
    return 4*sqrt(2)*fsum((4 if j%2 else 2)*sin(pi*j/n)**12 /
                           (theta+6-2*j/n)**2 for j in range(1,n))*2/(3*n)


def main():
    rows,grid,bounds = table('slices'),table('shell'),table('bounds')
    assert len(rows)==966 and len(grid)==6 and len(bounds)==10
    series=[]
    for i,run in enumerate(grid):
        group=rows[i*161:(i+1)*161]
        for j,row in enumerate(group):
            n,x,l,c,r,probe,field,mass,clock,count,signal=row
            assert n==run[0] and x==j/32 and l<c<r
            if x>=1:
                assert l<=probe<=r and int(clock)+1==count
            else:
                assert probe==field==clock==count==signal==0
        assert abs(group[-1][-1]-run[5])<1e-12
        series.append(group)
    probs=[[b[0],b[3],b[4],trial(b[0])] for b in bounds]
    assert all(0<r[3]<r[1]<r[2] for r in probs)
    assert abs(probs[3][-1]-grid[0][6])<1e-13
    echoes=[[r[0],r[4],r[5],r[14]] for r in table('echo')]
    assert all(e[0]==g[0] and 0<e[2]<e[3] for e,g in zip(echoes,grid))
    content=json.dumps(dict(series=series,bounds=probs,mass5=table('limits')[0][7],echoes=echoes),allow_nan=False,separators=(',',':'))
    (ROOT/'assets/silent-data.js').write_text('window.silentSignal='+content+';\n',encoding='utf-8')
    print(f'Outgoing shell: {len(rows)} slices, {len(probs)} bounds')


if __name__=='__main__':
    main()
