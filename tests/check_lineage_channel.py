"""Independent high-precision budget check, moment recursion and direct likelihood enumeration."""
from csv import DictReader
from decimal import Decimal as D, localcontext
from functools import lru_cache
from itertools import product
from math import exp, fsum, isclose, log, sqrt
from pathlib import Path

DATA = Path(__file__).resolve().parents[1]/'data'
PI = D('3.14159265358979323846264338327950288419716939937510582097494459230781640628620899')


def table(name):
    with (DATA/('lineage-channel'+name+'.csv')).open() as stream:
        return list(DictReader(stream))


def close(x,y):
    assert isclose(float(x),float(y),rel_tol=3e-12,abs_tol=3e-12),(x,y)


@lru_cache(None)
def tv(d,r):
    # Compute erf(d sqrt(r/2)) by the series of its integral, independently of libm erfc.
    z = d*(D(r)/2).sqrt()
    total = term = z
    for i in range(1,500):
        term *= -z*z/i
        part = term/(2*i+1)
        total += part
        if abs(part)<D('1e-65'):
            return 2*total/PI.sqrt()
    raise AssertionError('series did not converge')


def balanced(n,budget,channel):
    if budget<n:
        return D(0)
    m,r = divmod(budget,n)
    return channel(m)**(n-r)*channel(m+1)**r


def budgets(row):
    n,d = int(row['n']),D(row['d'])
    R,K = int(row['reads']),int(row['attempts'])
    assert divmod(R,n)==(int(row['r']),int(row['extra']))
    assert divmod(K,n)==(int(row['k']),int(row['plus']))
    target = D(row['target'])
    assert target==D('.95')
    prob = lambda count: (1+balanced(n,count,lambda r:tv(d,r)))/2
    route = lambda count: balanced(n,count,lambda k:1-D('.2')**k)
    assert prob(R-1)<target<=prob(R)
    assert route(K-1)<target<=route(K)
    for field,val in [('before',prob(R-1)),('success',prob(R)),('single',prob(n)),
                      ('online_before',route(K-1)),('online',route(K))]:
        close(row[field],val)


def brute(n,alpha):
    # A branch is absent, or reports a complete ordered descendant observation.
    laws = [(1.,0.),(0.,1.)]
    for i in range(n,0,-1):
        t = sqrt((1+alpha/(i+1))/2.4)
        edge = [(.2,.2)]
        for u,v in laws:
            edge.append((.4*((1+t)*u+(1-t)*v),.4*((1-t)*u+(1+t)*v)))
        laws = [(a*c*e,b*d*f) for (a,b),(c,d),(e,f) in product(edge,repeat=3)]
    close(fsum(p for p,q in laws),1)
    close(fsum(q for p,q in laws),1)
    return .5*fsum(max(p,q) for p,q in laws)


def tree(row):
    n,alpha = int(row['n']),int(row['alpha'])
    # Reverse recursion via the extinction probability of the dominating tree.
    extinct = 0.
    # Keep extra digits near extinction when a million nearly critical levels are iterated.
    absent = D(0)
    lower = 1.
    logtv = 0.
    for i in range(n,0,-1):
        lam = 1+alpha/(i+1)
        extinct = (.2+.8*extinct)**3
        absent = (1-(1+D(alpha)/(i+1))*(1-absent)/3)**3
        lower = lam*lower/(1+2*lam*lower/3)
        if logtv>-45:
            logtv += .5*log(lam/2.4)
    S = 1-extinct
    rho = exp(logtv)
    close(row['lambda_n'],1+alpha/(n+1))
    close(row['product'],(n+2)/2 if alpha==1 else (n+2)*(n+3)/6)
    close(row['survival'],S)
    close(row['conditional'],(1+rho)/2)
    close(row['selected'],(1+S*rho)/2)
    close(row['full_lo'],(1+max(lower,S*rho))/2)
    close(row['full_hi'],(1+min(S,sqrt(S*float(1-absent))))/2)
    if n<=2:
        assert float(row['full_lo'])<=brute(n,alpha)<=float(row['full_hi'])


def check_balancing():
    # Exhaust all allocations up to seven extra readings or seven extra attempts.
    for gain in (lambda r:tv(D('1'),r),lambda r:1-D('.2')**r):
        for total in range(3,11):
            optimum = max(gain(r)*gain(s)*gain(total-r-s)
                          for r in range(1,total) for s in range(1,total-r))
            assert abs(optimum-balanced(3,total,gain))<D('1e-70')


def main():
    depths = set(range(1,257))|{512,1024,10000,100000,1000000}
    cases = set(product(depths,(D('.5'),D('1'),D('2'))))
    with localcontext() as ctx:
        ctx.prec = 78
        check_balancing()
        for row in table(''):
            cases.remove((int(row['n']),D(row['d'])))
            budgets(row)
    assert not cases
    profiles = set(product(depths,(1,2)))
    for row in table('-tree'):
        profiles.remove((int(row['n']),int(row['alpha'])))
        tree(row)
    assert not profiles
    print('783 budgets, 522 tree bounds and exact observation enumeration through depth 2 OK')


if __name__=='__main__':
    main()
