"""Background receiver after the first reading. Units a_min=1 and c_light=1."""
from math import hypot, log10
if __package__:
    from .transition import solve, step, ELL, READ, write
else:
    from transition import solve, step, ELL, READ, write


def path(table, T, n=8192):
    """Conformal distance to the endpoint is cubic in the integration variable."""
    y,*state=table[round(READ*500)]
    assert y == READ
    duration=T-READ
    def nodes():
        nonlocal state,y
        for i in range(n+1):
            x=1-i/n
            left=duration*x**3
            after=T-left
            if i:
                state=step(y,state,after-y)
            y=after
            yield left,state[0],3*duration*x**2/n
    samples=list(nodes())
    assert abs(samples[-1][1]) < 5e-13
    def integrand(sample,p):
        left,r,jac=sample
        z=p*r
        gamma=hypot(1.,z)
        return jac/(gamma*(gamma+z))
    def advance(i,p):
        return (integrand(samples[i],p)+4*integrand(samples[i+1],p)+
                integrand(samples[i+2],p))/3
    lo,hi=0.,12000.
    for _ in range(48):
        mid=(lo+hi)/2
        if sum(advance(i,mid) for i in range(0,n,2)) > 3*ELL/32:
            lo=mid
        else:
            hi=mid
    p=(lo+hi)/2
    slip=0.
    for i in range(0,n,2):
        left,r,jac=samples[i]
        if i%(n//512)==0:
            z=p*r
            g=hypot(1.,z)
            yield left,log10(duration/left),p,g,1/(g*(g+z)),slip/ELL
        slip+=advance(i,p)
    assert abs(slip/ELL-3/32)<1e-13


if __name__=='__main__':
    table,(T,*_)=solve()
    coarse=list(path(table,T,4096))
    fine=list(path(table,T))
    assert len(fine)==len(coarse)==512
    print('start, end',fine[0],fine[-1])
    error=max(abs(a-b) for x,y in zip(coarse,fine) for a,b in zip(x,y))
    print('maximum absolute change',error)
    assert error < 2e-6
    write('transition-boost','remaining decades p gamma gap slip',fine)
