"""Local homogeneous probes at eta=.520 and the second detector window.

The gravity/scalar constraints are imposed at each sampled velocity. These
rows are distinct data, not successive points of a single solution.
"""
import csv
from math import exp, pi, sqrt
from pathlib import Path

if __package__:
    from . import parent
else:
    import parent


DATA = Path(__file__).resolve().parents[1] / 'data'
H = 1 / 512
FIELDS = 'dv H D N cs2 dv_dt energy_ratio'.split()
WINDOW = 's W Wpp ML'.split()


def section(r, B, dv):
    """v=1+dv, unchanged radius and clock value, no additional velocity."""
    g = 7*r
    H0 = B+g/2
    N = .02*r**6
    D = 1.01*N
    dg = -H0*g
    dB = r*r+B*g/2-N/2
    p = D-6*B*g
    P = 1.5*(D-N)-4*B*g+4*g*g
    dP = -9*H0*(D-N)-4*dB*g+(8*g-4*B)*dg
    n = D-N-4*B*g+2*g*g
    t1 = -(3*B+2*g)*D+3*N*(g-B)
    t2 = dP+g*(P+2*p)+18*B*g*g
    t3 = -12*B*g*g+2*g*P
    t4 = 12*g**3
    v = 1+dv
    b = dv*(1+dv/2)
    F = b*(p+b*(P+6*g*g*b))
    theta = sqrt(B*B+F/3)
    z = (2*b*B**2 + v*v*F/3)/(v*theta+B)
    dh = F/(3*(theta+B)) + g*dv*(3+dv*(3+dv))/2
    d = D+2*P*b+18*g*g*b*b+6*g*z
    n0 = N+b*(n+6*g*g*b)
    force = -b*(t1+b*(t2+b*(t3+b*t4)))-3*z*(n0+2*g*z)
    acceleration = force/d
    spatial = n0+4*g*z+2*g*acceleration
    return (dv, H0+dh, d, spatial, spatial/d, acceleration,
            dh*(2*H0+dh)/(H0**2+r**2))


def contact(s, r, hubble, h_inf):
    """Mixed J=0 high-energy contact test, with two identical-pair factors."""
    y = min(16*s-14,18-16*s)
    if y <= 0 or y >= 1:
        return s, float(y >= 1), 0., 0.
    # Keep the derivative on the nearly flat side even when W rounds to 1.
    small = 1/(1+exp(abs(1/y-1/(1-y))))
    w = small if y < .5 else 1-small
    product = small*(1-small)
    f = y**-2+(1-y)**-2
    wp = (16 if s < 1 else -16)*product*f
    wpp = 256*product*((1-2*w)*f*f-2/y**3+2/(1-y)**3)
    curvature = (wpp-2*H*hubble*wp/r)/(.02*H*H*r**4)
    scale = sqrt(sqrt(2)*h_inf**2*abs(curvature)/(16*pi))
    return s,w,curvature,scale


def solve(n=40000):
    states, (_,h_inf) = parent.solve(n)
    r,B = next(state[:2] for eta,state,_ in states if eta == .520)
    cone = [section(r,B,i*2e-9) for i in range(-300,101)]
    # Integrate the regular pair from the conformal endpoint towards the past.
    def rhs(_,state):
        r,hubble = state
        return H*hubble,-H*r*(1-.01*r**4)
    state = 0.,h_inf
    profiles = []
    for j in range(18*256+1):
        s = j/4096
        if j >= 14*256:
            profiles.append(contact(s,*state,h_inf))
        state = parent.advance(rhs,s,state,1/4096)
    return cone,profiles


def main():
    cone,profiles = solve()
    for name,header,rows in [('cutoff',FIELDS,cone),('cutoff-window',WINDOW,profiles)]:
        with (DATA/(name+'.csv')).open('w',newline='') as stream:
            writer = csv.writer(stream,lineterminator='\n')
            writer.writerow(header)
            writer.writerows(rows)
        print(name,len(rows),'samples')
    for left,right in zip(cone,cone[1:]):
        if left[3]*right[3] <= 0:
            print('N=0 bracket',left[0],right[0])
    for j in (17,14):
        print('window sample maximum',max((row[3],row[0]) for row in profiles
                                          if j <= 16*row[0] <= j+1))


if __name__ == '__main__':
    main()
