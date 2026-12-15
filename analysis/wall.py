"""Build the two independent gravitational evolutions and the proper thickness scan.
No installed libraries beyond Python, C++17. The binaries are temporary.
"""
import csv
from math import sin, sqrt
from pathlib import Path
from os import environ
from tempfile import TemporaryDirectory
import subprocess

if __package__:
    from .parent import C0, XB, advance, profile, S, write
else:
    from parent import C0, XB, advance, profile, S, write

HERE=Path(__file__).resolve().parent
DATA=HERE.parent/'data'
MAIN={'g2':(2000,1,.01,0,.55,0),'g4':(4000,1,.01,0,.55,0),
      'g8':(8000,1,.01,0,.55,0),'g16':(16000,1,.01,0,.55,40),
      'vac':(8000,1,0,0,.55,0),'buffer':(8000,1,-.01,.05,.4,0),
      't1':(250000,0,0,0,.55,0),'t2':(500000,0,0,0,.55,0),
      't4':(1000000,0,0,0,.55,0),'t8':(2000000,0,0,0,.55,40)}
FOCUS=[4000,8000,16000,32000,1000000,2000000,4000000,8000000]


def compute(folder):
    for stem in ('wall','focus'):
        subprocess.run([environ.get('CXX','c++'),'-std=c++17','-O3',str(HERE/(stem+'.cpp')),'-o',str(folder/stem)],check=True)
    for tag,args in MAIN.items():
        print('Evolution',tag,flush=True)
        target=('wide' if args[1] else 'thin') if args[-1] else 'unused'
        with (folder/target).open('w') as out,(folder/tag).open('w') as err:
            subprocess.run([str(folder/'wall'),*map(str,args)],check=True,stdout=out,stderr=err)
    for n in FOCUS:
        wide=n<1000000
        with (folder/('f'+str(n))).open('w') as out:
            subprocess.run([str(folder/'focus'),str(n),str(int(wide)),'.01' if wide else '0'],check=True,stdout=out)


def parse(path):
    with path.open() as f:
        return [list(map(float,row)) for row in csv.reader(f)]


def record(folder):
    controls=[]
    for tag,(n,wide,amp,extra,cfl,_) in MAIN.items():
        rows=parse(folder/tag)
        assert len(rows)==(191 if wide else 21)
        controls.extend((tag,n,amp,extra,cfl,*r) for r in rows)
    write('wall','run n amp extra cfl time peak maxCompact minPlus maxMinus minY maxY constraint reduction l1 l1red maxRic compact plus minus ric R sigma Y dt',controls)
    for label in ('thin','wide'):
        rows=parse(folder/label)
        assert len(rows)==(2761 if label=='thin' else 6740)
        write('wall-'+label,'time x compact Y plus minus ric R sigma',rows)
    rows=[]
    for n in FOCUS:
        sample=parse(folder/('f'+str(n)))
        assert len(sample)==(191 if n<1000000 else 11)
        rows.extend((n,*r) for r in sample)
    write('wall-focus','n time compact plus minus ric R sigma Y',rows)


def start():
    with (DATA/'parent.csv').open() as f:
        row=next(csv.DictReader(f))
    r,h=float(row['r']),float(row['H'])
    assert abs(r-.8960743694642785)<1.e-12 and abs(h+.19585723871311234)<1.e-12
    rb=sin(XB)/r
    e=r*r+h*h
    v=3*e-C0*r**6
    def mass(y,a):
        return (rb**3*y*y*(v+C0*r**6*profile(y)[0]**2),)
    z=(rb**3*e,)
    for j in range(200):
        z=advance(mass,1+j/20000,z,1/20000)
    return v,(1.01*rb,sqrt(1-z[0]/(1.01*rb)))


def factors(n):
    # Width-independent quadrature coefficients at all RK4 substages.
    a=[]
    for j in range(2*n+1):
        t=j/(2*n)
        d=S(t)
        ds=0. if t in (0,1) else d*(1-d)*(t**-2+(1-t)**-2)
        a.append((S(1.5-2*d),ds*ds))
    return a


def thickness(params,table,delta,width):
    V,(r,p)=params
    n=(len(table)-1)//2
    low,pos=p,0
    def f(i,r,p):
        level,d2=table[i]
        return width*p,width*(1-p*p-r*r*V*level)/(2*r)-r*(delta*delta/width)*d2/4
    for j in range(n):
        i=2*j
        a,b=f(i,r,p)
        c,d=f(i+1,r+a/(2*n),p+b/(2*n))
        g,h=f(i+1,r+c/(2*n),p+d/(2*n))
        m,k=f(i+2,r+g/n,p+h/n)
        r+=(a+2*c+2*g+m)/(6*n)
        p+=(b+2*d+2*h+k)/(6*n)
        if p<low:
            low,pos=p,(j+1)/n
    return low,pos,p,r


def scan():
    params=start()
    table=factors(3000)
    print('outer slice initial values',params)
    series=[]
    for delta in (.0001,.09):
        left,right=.5*delta**2,.04
        for _ in range(54):
            middle=(left+right)/2
            if thickness(params,table,delta,middle)[0]>0:
                right=middle
            else:
                left=middle
        print('width estimate',delta,right,thickness(params,table,delta,right))
        for j in range(-40,41):
            ratio=1+j*.005
            width=right*ratio
            series.append((delta,ratio,width,*thickness(params,table,delta,width)))
    write('wall-width','delta ratio width minimum arg end radius',series)


if __name__=='__main__':
    with TemporaryDirectory() as root:
        compute(Path(root))
        record(Path(root))
    scan()
