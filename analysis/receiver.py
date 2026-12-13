"""Measured outgoing-current mode and the energy cost of replacing one local oscillator."""
from math import fsum, pi, sqrt, cos, exp, atan, sin
from central import shape
from coherent import pulse, quad, MASS, SIZE2
from transit import save


def real(n):
    grid=[(x,w,*shape(x)) for x,w in quad(-1,1,n)]
    i=fsum(w*p*p for x,w,p,q in grid)
    k=fsum(w*q*q for x,w,p,q in grid)
    diag=fsum(w*v*((p-u)/(x-y) if x!=y else q)**2
              for x,w,p,q in grid for y,v,u,_ in grid)
    cross=fsum(2*w*p*p/(1-x*x) for x,w,p,q in grid if abs(x)<1)
    return i,k,diag/2+cross


def spectral(n,limit):
    grid=[(x,2*w*pulse(x)) for x,w in quad(0,1,n)]
    values=[(q,w*fsum(p*cos(q*x) for x,p in grid)**2) for q,w in quad(0,limit,n*limit//10)]
    return [fsum(y*x**m for x,y in values) for m in (1,2,3,4)]


def integrate(n,limit):
    i,k,j3=real(n)
    j,m2,m3,m4=spectral(n,limit)
    return dict(n_grid=n,limit=limit,I=i,K=k,J=j,J3=j3,J3_freq=m3,
                err2=m2/pi-i,err4=m4/pi-k,overlap=pi*i/sqrt(j*j3))


def cost(r,q2,p2,d=.04):
    i,k,j,j3=(r[t] for t in ('I','K','J','J3'))
    vp=j/(2*pi*i)
    vq=j3/(2*pi*i)
    c=(q2*i/(p2*k))**.25
    extra=(vp*k/i-vq)/2
    direct=(c*c*p2*k/i+q2/(c*c))/2-vq
    E=(direct+extra)/d
    return dict(scale=c,E_direct=direct/d,E_rest=extra/d,E=E,ratio=E/MASS,
                rho_cap=.41*MASS/E,n_total=2*vp*vq+c*c*vq*p2+vp*q2/(c*c)-1)


def sign_noise(sigma):
    # X^2 distributed as Chi-square(5)/2. One-sided tail of a t(5) variable.
    if sigma<=0:return 0.
    angle=atan(sqrt(2)*sigma)
    return (angle-2*sin(2*angle)/3+sin(4*angle)/12)/pi


def main():
    values=[]
    for n,limit in ((128,80),(256,160),(512,320),(1024,640)):
        r=integrate(n,limit)
        values.append(r)
        print(r,flush=True)
    save('receiver-check.csv',values)
    n=MASS*.04*r['J']/(pi*r['I'])
    weak=4e-12*SIZE2*r['J']
    def success(occupation):
        return .5+sqrt(2/pi*occupation*(1-occupation))*r['overlap']
    codes=[]
    for name,q2,p2 in [('basis',1.,1.),('half',2.5,7/6)]:
        codes.append(dict(code=name,**cost(r,q2,p2),budget=n,nominal=weak,
                    P_budget=success(n),P_nominal=success(weak),P_max=success(.5)))
        print(codes[-1])
    save('receiver.csv',codes)
    save('receiver-noise.csv',[dict(sigma=j/100,success=1-sign_noise(j/100)) for j in range(201)])


if __name__=='__main__':
    main()
