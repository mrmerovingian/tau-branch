"""Checks independent of plotting. Use --proof to regenerate the full certificate."""
import csv
import sys
from decimal import Decimal as Q, getcontext
from fractions import Fraction as F
from pathlib import Path

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from analysis import shear, shear_bounds as proof


def load(key):
    with (ROOT/'data'/(key+'.csv')).open() as stream:
        return list(csv.DictReader(stream))


def point(x):
    v=F(x)*proof.S
    return proof.Taylor(proof.Box(int(v//1),int(-(-v//1))))


def contains(interval,value):
    box=interval.c[0]
    assert box.lo<=value*proof.S<=box.hi,(box.pretty(),float(value))


def exact(i):
    """Non-subtracted form from the field equations. Exact rational substitutions."""
    r=F(i%27+12,40)
    h=F(i%17-7,8)
    g=F(i%19-9,7)
    gp=F(i%29-11,9)
    gpp=F(i%31-13,5)
    n=r**6/50
    d=101*n/100
    hp=r*r+(gp+h*g-g*g/2-n)/2
    dp=F(i%7-3,5)*d
    geo=(r,h,hp,g,gp,gpp,n,d,dp)
    z=F(i%41-20,10**7)
    m=F(i%11-5,10**6)
    u,s=F(i%23-10,10000),F(i%13-5,10000)
    f,k=F(i%7-4,1000),r**2
    v=1+z
    H=h+m+g*(v**3-1)/6
    X=v**2/2
    b=X-F(1,2)
    k0=-2*hp-3*h*h-r*r
    k1=-2*hp+2*r*r-3*h*g
    k2=d-k1+gp-6*h*g-3*g*g/2
    dn=-6*h*n
    k1p=dn-gpp-4*(hp*g+h*gp)+g*gp
    k2p=dp-k1p+gpp-6*(hp*g+h*gp)-3*g*gp
    # U(1) fixed by the homogeneous phi equation with zero acceleration.
    U0=3*h*(k1+gp)+g*(6*h*h+3*(hp+h*h))
    U=U0+k1p+k1p*b+k2p*b*b/2-2*X*(k1p+k2p*b)+2*X*gpp*b
    K=k0+k1*b+k2*b*b/2
    Kx=k1+k2*b
    V=Kx-2*gp*b+2*X*gp
    D=Kx+2*X*k2-2*gp*b-2*X*gp+6*g*v*H+6*X*X*g*g
    if D< F(1,10**8):
        return 0
    P=K-2*X*b*gp
    rho=2*X*(Kx-b*gp)+3*g*H*v**3-K
    R=(rho+3*P)/2+u*u
    A=(U-3*H*v*V+g*v*v*(R+6*s*s-6*H*H))/D
    N=V+4*H*g*v-2*X*X*g*g+2*g*A
    hd=-H*H-2*s*s-R/3+g*v*v*A/2
    md=hd-v*hp-v*gp*(v**3-1)/6-g*v*v*A/2
    rhs,symbol=proof.rhs(tuple(map(point,geo)),tuple(map(point,(z,m,u,s,f,k))))
    for obj,y in zip(symbol,(H,D,N-2*g*v*s,N+4*g*v*s)):
        contains(obj,y)
    for obj,y in zip(rhs,(A,md,-3*H*u,-3*H*s-4*k*f/3,6*(1+f)*s,-2*k*(H+4*s))):
        contains(obj,y/(r*v))
    return 1


def smooth():
    # Derivatives by formal inversion of 1 + exp[1/x - 1/(1-x)].
    getcontext().prec=84
    for m in [240,320,640,5120]:
        for i in sorted({0,1,m//120,m//100,m//70,m//40,m//8,m//2-1,m//2,m-4,m-1}):
            jets=proof.step(i,m,1,3)
            for j in range(5):
                x=(Q(i)+Q(j)/4)/m
                if x==0 or x==1:
                    s=[x]+[Q(0)]*5
                else:
                    d=[(-1)**k/x**(k+1)-1/(1-x)**(k+1) for k in range(6)]
                    if d[0]>500:
                        continue
                    e=[d[0].exp()]
                    for k in range(1,6):
                        e.append(sum(h*d[h]*e[k-h] for h in range(1,k+1))/k)
                    s=[1/(1+e[0])]
                    for k in range(1,6):
                        s.append(-s[0]*sum(e[h]*s[k-h] for h in range(1,k+1)))
                for k,obj in enumerate(jets):
                    for p,b in enumerate(obj.c):
                        v=s[p+k]*[1,p+1,(p+1)*(p+2)][k]*proof.S
                        assert b.lo<=v<=b.hi,(m,i,j,k,p,b.pretty(),v)


def main():
    assert sum(exact(i) for i in range(512))>485
    smooth()
    rows=load('shear')
    # Refine the grid. No floating plot is used in the interval proof.
    dense={(r[0],r[3]):r for r in shear.trajectories(80000)}
    groups={}
    for row in rows:
        t=int(row['tag'])
        vals=list(map(float,row.values()))
        groups.setdefault(t,[]).append(vals)
        if (t,vals[3]) not in dense: # first negative test may be one half step earlier
            assert t==5 and vals[8]<0 and abs(vals[3]-max(t0 for k,t0 in dense if k==5))<.00002
            continue
        for i,(x,y) in enumerate(zip(vals,dense[t,vals[3]])):
            assert abs(x-y)<(2e-5 if i in (7,8) else 1e-8),(t,vals[3],i,x,y)
        assert vals[9]<3e-16
    assert len(rows)==3892 and len(groups)==6
    for i,row in enumerate(load('shear-bounds')):
        assert int(row['minD'])>proof.S//250
        if i<2:
            assert min(int(row[k]) for k in ('minN12','minN3'))>proof.S//125
        else:
            lo=F(int(row['left']),int(row['left_den']))
            hi=F(int(row['right']),int(row['right_den']))
            assert max(int(row[k]) for k in ('endH12','endH3'))<0
            seq=groups[i]
            j=next(k for k,z in enumerate(seq) if min(z[7:9])<0)
            left,right=seq[j-1:j+1]
            x,y=min(left[7:9]),min(right[7:9])
            assert lo<left[3]+x*(right[3]-left[3])/(x-y)<hi
        if '--proof' in sys.argv:
            assert list(map(str,proof.verify(proof.CASES[i])))==list(row.values())
    for row in load('shear-gradient'):
        _,_,g,n,d,crit,light=map(float,row.values())
        assert abs(4*g*g*crit**2/(n*d)-1)<1e-14
        assert abs((n/d)**.5+2*abs(g)*light/d-1)<1e-14
    print('Passed: field identities, jets, 6 trajectories at two resolutions, 4 certificates, cone thresholds')


if __name__=='__main__':
    main()
