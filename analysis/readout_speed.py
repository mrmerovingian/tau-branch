"""Speed of the radius prescription, relative to the comoving local tetrad.
Signed values for the outer sensor label. No moving instrument is assumed.
"""
from csv import DictReader, DictWriter
from math import asin, cos, sin, sqrt
from readout_front import ROOT, H, background


def speeds():
    T, mu = background()
    xi = .98-T+H*30/32
    norm = sqrt(.02)*(H*mu)**3
    with (ROOT/'data/readout-front.csv').open() as fp:
        data = [{k:float(v) for k,v in r.items()} for r in DictReader(fp)]
    base = {r['s']:r['theta'] for r in data if r['pico']==0}
    for r in data:
        if r['s']>33/32:
            continue
        c,z,y,p,q,t,s,b = (r[k] for k in ('c','Z','Y','p','q','theta','s','pico'))
        h_f = sqrt(1-H**2*c*c+(norm/mu)**2*c**6/6)
        h_a = sqrt(1-H**2*z*z+(norm/mu)**2*y/6+3*(b*1e-12)**2*(p*p+q*q))
        clock=sqrt(y)/c**3
        xi_r=asin(z/c*sin(xi))
        radius=sin(xi)/(mu*H*c)
        speed=mu*radius*(h_f*clock-h_a)/cos(xi_r)
        gap=(.98-T+H*(.125-r['I'])-xi_r)/(mu*H*z)
        yield dict(pico=int(b),s=s,clock=clock,time=t/base[s],scale=c/z,
                   H=mu*h_a,H0=mu*h_f,deltaH=h_a/h_f-1,HR=mu*radius*h_a,
                   speed=speed,radius=radius,xi=xi_r,proper=gap)


if __name__=='__main__':
    out=list(speeds())
    with (ROOT/'data/readout-speed.csv').open('w',newline='') as fp:
        writer=DictWriter(fp,fieldnames=list(out[0]),lineterminator='\n')
        writer.writeheader()
        writer.writerows(out)
