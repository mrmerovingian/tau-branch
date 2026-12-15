"""Accessibility of boundary signs on a dyadic tree in the flat de Sitter patch."""
from csv import DictWriter
from math import exp, expm1, log, log1p, sqrt
from pathlib import Path

DATA = Path(__file__).resolve().parents[1]/'data'
SCENARIOS = ((.8,.1),(1.,.1),(.8,.2),(1.,0.))


def survive(k,v):
    return 1. if v>=1 else -expm1(k*log1p(-v))


def accuracy(n,m,p,theta,local):
    # Local: either sign of the first spatial digit, then only one address per parent.
    if local and m==1:
        s = p**n*(2-p**n)
        return s,(1+s*theta**n)/2,(1+s*theta**n)/2
    s = x = L = 1.
    for depth in range(n,0,-1):
        k = 2*m if depth==1 or not local else m
        s = survive(k,p*s)
        x = survive(k,p*theta**2*x)
        L = k*p*theta**2*L/(1+(k-1)*p*theta**2*L)
    lower = max(L,s*theta**n)
    upper = min(s,sqrt(s*x))
    assert lower<=upper+1e-13
    return s,(1+lower)/2,(1+upper)/2


def bound(n,m,p,e):
    theta = 1-2*e
    sa,al,ah = accuracy(n,m,p,theta,False)
    sl,ll,lh = accuracy(n,m,p,theta,True)
    cut = max(1,n-3)
    return dict(n=n,m=m,p=p,e=e,theta=theta,lambda_local=m*p*theta**2,
                lambda_all=2*m*p*theta**2,addresses=2**n,total=(2*m)**n,visible=2*m**n,
                mean_all=(2*m*p)**n,mean_local=2*(m*p)**n,
                survival_all=sa,survival_local=sl,local_lo=ll,local_hi=lh,
                all_lo=max(al,ll),all_hi=ah,conditional=(1+theta**n)/2,cut=cut,
                stored_hi=accuracy(cut,m,p,theta,True)[2])


def window(ht):
    reach = -expm1(-ht)
    aperture = reach+exp(-ht)/32
    return dict(ht=ht,reach=reach,aperture=aperture,hit=int(ht>=log(8/5)),
                inside=int(ht>=log(31/20)),neighbour=int(ht>=log(4)))


def save(name,rows):
    with (DATA/(name+'.csv')).open('w',encoding='utf-8',newline='') as out:
        writer = DictWriter(out,fieldnames=rows[0],lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)
    print(name,len(rows))


def main():
    save('lineage-cone',[bound(n,m,p,e) for m in (1,2) for p,e in SCENARIOS
                         for n in range(1,129)])
    sample = {i/100 for i in range(201)}|{log(31/20),log(8/5),log(2),log(4)}
    save('lineage-cone-window',[window(t) for t in sorted(sample)])


if __name__=='__main__':
    main()
