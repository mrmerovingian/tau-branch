"""Critical Kantowski-Sachs contraction. Lengths in units of Lambda**(-1/2)."""
from math import exp, log, sqrt, log1p, pi
import json
from origin import rk4
from radar import ROOT, table

K=2/3
VSHIFT=K*(1-log(8/3))
R0=.9
RADII=(.75,2/3,.5)
SCALES=[2**k for k in range(3,17)]


def evolution(L,N,span=32.,radii=RADII):
    """Integrate in z=-log(a). Avoid storing exponentially small D or a in state."""
    D=exp(-L)
    R2=1-D
    Z=(L-log(L))/2
    G=K*(L-log(L))

    def rates(z,X,y,V,field,time):
        r2=exp(-2*X)
        # inv = D/C^2, theta = 1 - V*inv
        if 2*z<=L:
            b=exp(2*z-L)
            inv=b/(r2*r2+V*b)
            theta=r2*r2/(r2*r2+V*b)
        else:
            b=r2*r2*exp(L-2*z)
            inv=1/(V+b)
            theta=b*inv
        num=R2-r2*y
        p=num/(1+sqrt(1+num*inv))
        return p*inv,2*(p*theta/r2-y),4*p*theta,sqrt(2*R2*inv),r2*sqrt(inv)

    z=max(0.,Z-span)
    # Linearised start. Error order exp(-2*span), below double precision at 32.
    y0=(1+2*exp(-3*z))/3
    value=(-.5*log1p(-D) if z==0 else 0.,y0,4/3*(z-(1-exp(-3*z))/3),0.,0.)
    step=1/N
    freeze=Z+span
    results=[]
    for radius in (R0,*radii):
        Xend=-log(radius)
        while z<freeze and value[0]<Xend:
            dz=min(step,freeze-z)
            after=rk4(rates,z,value,dz)
            if after[0]>=Xend:
                lo,hi=0.,dz
                for _ in range(50):
                    h=(lo+hi)/2
                    if rk4(rates,z,value,h)[0]<Xend:
                        lo=h
                    else:
                        hi=h
                value=rk4(rates,z,value,h)
                z+=h
                break
            value=after
            z+=dz
        X,y,V,phi,eta=value
        if z>=freeze and X<Xend:
            # In the tail keep the constant limit of U/C, integrate d eta/dz exactly.
            p=R2/(1+sqrt(1+R2/V))
            slope=p/V
            dz=(Xend-X)/slope
            eta+=(exp(-2*X)-radius**2)/(2*slope*sqrt(V))
            phi+=dz*sqrt(2*R2/V)
            value=(Xend,0.,V,phi,eta)
            z+=dz
        if radius==R0:
            start=phi
            continue
        r2=radius**2
        b=exp(L-2*z)
        S=V+b*r2*r2
        num=R2-b*r2*(1-r2)
        p=num/(1+sqrt(1+num/S))
        tide=R2-p*p/S-r2*b
        assert tide>0
        logB=2*z-L+4*Xend+log(tide)
        delta=log(R0/radius)
        field=phi-start
        mean2=(field/(2*delta))**2
        residual=logB-2*mean2*Xend+log(mean2)
        price_log=log(eta)-L/2
        results.append([L,radius,N,V-G,VSHIFT,field,logB,field/sqrt(logB),
                        sqrt(2)*delta/sqrt(Xend),eta/sqrt(G),1-r2,price_log,
                        residual,3*Xend+2-log(2),z-Z-(2*V+.5)*Xend])
    return results


def main():
    rows=[v for L in SCALES for N in (32,64,128) for v in evolution(L,N)]
    table('nariai-critical.csv',
          'L r1 N W_shift W_limit field log_tide coefficient limit scaled_length length_limit log_plateau_cost residual residual_limit phase_shift',
          rows)
    fine=[a for a in rows if a[2]==128]
    (ROOT/'assets/nariai-data.js').write_text('window.nariai59='+
        json.dumps(fine,allow_nan=False,separators=(',',':'))+';\n',encoding='utf-8')
    print('Rows',len(rows),'energy infimum',pi/4)
    for v in fine[2::3]:
        print(*[round(v[i],8) for i in (0,3,5,6,7,9,11,12,14)])


if __name__=='__main__':
    main()
