"""Single-descendant Gaussian relay budgets and bounds for inhomogeneous trees."""
from csv import DictWriter
from math import erfc, exp, fsum, log, log1p, sqrt
from pathlib import Path

DATA = Path(__file__).resolve().parents[1]/'data'
HORIZONS = (*range(1,257),512,1024,10000,100000,1000000)
P = .8
TARGET = .95


def minimum(n,target,log_gain):
    """Least integer budget for a product of increasing log-concave gains."""
    def value(cost):
        r,s = divmod(cost,n)
        if not r:
            return 0.
        return exp((n-s)*log_gain(r)+s*log_gain(r+1))
    lo,hi = n-1,n
    while value(hi)<target:
        hi *= 2
    while hi-lo>1:
        mid = (lo+hi)//2
        if value(mid)<target:
            lo = mid
        else:
            hi = mid
    return hi,*divmod(hi,n),value(lo),value(hi)


def local(n):
    attempts,k,plus,prev,online = minimum(n,TARGET,lambda j:log1p(-(1-P)**j))
    for d in (.5,1.,2.):
        def log_theta(r):
            return log1p(-erfc(d*sqrt(r/2)))
        reads,r,extra,last,theta = minimum(n,2*TARGET-1,log_theta)
        yield dict(n=n,d=d,target=TARGET,reads=reads,r=r,extra=extra,
                   before=(1+last)/2,success=(1+theta)/2,single=(1+exp(n*log_theta(1)))/2,
                   attempts=attempts,k=k,plus=plus,online_before=prev,online=online)


def tree(n,alpha):
    # Three slots per vertex. Products telescope for the two chosen profiles.
    prod = (n+2)/2 if alpha==1 else (n+2)*(n+3)/6
    invsum = fsum(2/(j+2) for j in range(n)) if alpha==1 else 3-6/(n+2)
    rho = exp(.5*(log(prod)-n*log(3*P)))
    survive = upper = 1.
    for i in range(n,0,-1):
        # Work from the leaves towards the root, resolving early and late edges separately.
        v = P*survive
        survive = v*(3-v*(3-v))
        u = (1+alpha/(i+1))*upper/3
        upper = u*(3-u*(3-u))
    L = 1/(1/prod+2*invsum/3)
    lo = max(L,survive*rho)
    hi = min(survive,sqrt(survive*upper))
    assert upper<=1/(1/prod+invsum/3)+1e-11
    assert 0<=lo<=hi+1e-12<=1+1e-12
    return dict(n=n,alpha=alpha,lambda_n=1+alpha/(n+1),product=prod,survival=survive,
                conditional=(1+rho)/2,selected=(1+survive*rho)/2,
                full_lo=(1+lo)/2,full_hi=(1+hi)/2)


def save(name,rows):
    with (DATA/(name+'.csv')).open('w',encoding='utf-8',newline='') as out:
        writer = DictWriter(out,fieldnames=rows[0].keys(),lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)
    print(name,len(rows))


def main():
    save('lineage-channel',[x for n in HORIZONS for x in local(n)])
    save('lineage-channel-tree',[tree(n,a) for n in HORIZONS for a in (1,2)])


if __name__=='__main__':
    main()
