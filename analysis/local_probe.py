"""A causal write pulse and one post-bounce gapless detector in fixed dust."""
from math import sqrt, pi, fsum, exp, sin, log, log1p
from coherent import pulse, slope, quad, MASS, SIZE2
from transit import save

D=.04


def moments(n):
    grid=quad(0,1,n)
    f=fsum(w*pulse(z) for z,w in grid)
    f2=fsum(w*pulse(z)**2 for z,w in grid)
    i=2*fsum(w*slope(z)**2 for z,w in grid)
    h=fsum(w*pulse(2*z-1)*(-slope(z)) for z,w in grid)
    return i,h,f2-f*f


def info(b):
    if abs(b)<1e-4:
        return fsum(b**(2*i)/(2*i*(2*i-1)) for i in range(1,5))/log(2)
    return ((1+b)*log1p(b)+(1-b)*log1p(-b))/(2*log(2))


def readout(i,h,v,j,write,read):
    zeta=sqrt(write*MASS*D/i)
    gamma=sqrt(read*MASS*D/(2*i))
    shift=2*zeta*h
    contrast=exp(-2*gamma*gamma*j/pi)*sin(2*gamma*shift)
    return dict(write=write,read=read,zeta=zeta,gamma=gamma,mu=shift,
                success=.5+.5*contrast,TV=contrast,information=info(contrast),
                limit=.5+2*D*MASS*sqrt(write*read*v/i))


def main():
    # J1 is the twice-checked vacuum moment of the unscaled smooth pulse.
    import csv
    from transit import DATA
    with (DATA/'receiver-check.csv').open() as f:
        j=float(list(csv.DictReader(f))[-1]['J'])
    rows=[]
    for n in [128,256,512,1024,2048]:
        i,h,v=moments(n)
        rows.append(dict(N=n,I=i,H=h,V=v,J=j,**readout(i,h,v,j,.5,.5)))
    save('probe-check.csv',rows)
    print(rows[-1])
    data=[]
    for budget in (1.,.01,.0001,8e-12*i/(2.13*D)):
        for x in range(101):
            data.append(dict(budget=budget,share=x,
                         **readout(i,h,v,j,budget*x/100,budget*(100-x)/100)))
        print(data[-51])
    save('probe.csv',data)


if __name__=='__main__':
    main()
