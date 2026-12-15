"""Dirichlet energy in optical distance on the zero-amplitude relay rays."""
from math import exp, fsum
if __package__:
    from .relay import H, DETECTOR, DELTA, ETA, moments, shape, quad, central, DATA
    from .loaded import I
    from .tess import store
else:
    from relay import H, DETECTOR, DELTA, ETA, moments, shape, quad, central, DATA
    from loaded import I
    from tess import store


def scale(z):
    # z = (t-T)/delta
    if z < 1:
        return exp(DELTA*(.5-z+moments(z)[1]))
    return exp(H*DELTA*moments(z-1)[1])


def mesh():
    a=[scale(j/16) for j in range(33)]
    d=[1/(H*a[-1])]
    for j in reversed(range(32)):
        d.append(d[-1]+DELTA*quad(lambda z:1/scale(z),j/16,(j+1)/16))
    return a,d[::-1]


def table():
    a,d=mesh()
    xd=DETECTOR-exp(-.8)/H
    xt=a[0]*(xd+d[0])
    assert abs(xt-central()[1])<2e-12
    base=quad(lambda z:shape(z)[0]*(1/scale(z)+H/scale(z+1)),0,1)/I
    for m in range(-20,21):
        b=m/40
        K=a[0]/((1+xt)*exp(ETA*b))
        X=xd+(1+xt)/a[0]*(exp(ETA*b)-1)
        r=[X+v for v in d]
        z=[1/(u*v) for u,v in zip(a,r)]
        E=K*base
        start=z[0]
        end=H*K*X*z[-1]
        for n in (1,2,4,8,16,32):
            h=32//n
            poly=start+end+K*fsum((z[j+h]-z[j])**2/(1/r[j+h]-1/r[j])
                                    for j in range(0,32,h))
            yield b,n,K,X,E,poly


if __name__=='__main__':
    rows=list(table())
    store('kinetic','b n K X energy polygon',rows)
    for b,n,K,X,E,p in rows:
        if not b:
            print(n,E,p)
    print('ranges by n',[(n,min(r[-1] for r in rows if r[1]==n)) for n in (1,2,4,8,16,32)])
