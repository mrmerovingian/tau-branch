"""Physical free flight versus a prescribed areal radius on A=0 backgrounds."""
from csv import DictReader,DictWriter
from math import cos,sqrt,hypot
from readout_front import ROOT,H,background,rk

DATA=ROOT/'data'
LIMIT=.0581
C=299792.458


def initial(mu):
    def rhs(s,state):
        z=state[0]
        return (sqrt(1-(H*z)**2+mu**4*(H*z)**6/300),)
    state=(0.,)
    for i in range(120):
        state=rk(rhs,i/80,state,1/80)
    return state[0]


def rows():
    _,mu=background()
    zi=initial(mu)
    with (DATA/'readout-front.csv').open() as f:
        z={(r['pico'],r['s']):float(r['Z']) for r in DictReader(f)}
    with (DATA/'readout-speed.csv').open() as f:
        for row in DictReader(f):
            key=row['pico'],row['s']
            rate=float(row['HR'])
            site=rate+float(row['speed'])*cos(float(row['xi']))
            ratio=z[key]/zi
            v=LIMIT*ratio/hypot(sqrt(1-LIMIT**2),LIMIT*ratio)
            yield dict(**row,site=site,delta=site/rate-1,z=z[key],zi=zi,
                       max_speed=v,max_kms=C*v,change=v/LIMIT-1)


if __name__=='__main__':
    table=list(rows())
    with (DATA/'sensor-motion.csv').open('w',newline='') as f:
        out=DictWriter(f,table[0].keys(),lineterminator='\n')
        out.writeheader()
        out.writerows(table)
    print(next(r for r in table if r['pico']=='190' and r['s']=='1.0'))
