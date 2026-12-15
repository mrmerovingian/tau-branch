"""Independent rational checks of the spherical KGB null identity and examples.

No background evolution code is imported. The geometric and causal arguments
and the assumptions on the auxiliary matter are in notes/transition-cone.md.
"""
from fractions import Fraction as F
from random import Random


def null_symbol():
    rng = Random(310031)
    for case in range(320):
        u, v, a, b, c, h, j, C, Kxx, alpha, ax, ap, signal = (
            F(rng.randint(-20, 20), 11) for _ in range(13))
        if case % 4 == 0:
            u = F(0)
        if case % 4 == 1:
            v = F(0)
        # Hessian projections (a,b,c)=(phi_kk,phi_kl,phi_ll).
        # Start with the full 4D symbol in the null frame k.l=-1.
        X = u*v
        Xk, Xl = v*a+u*b, u*c+v*b
        Q = -2*(b+h*v+j*u)
        Y = -v*Xk-u*Xl
        metric = C+2*X*ap-2*alpha*Q-ax*Y-2*X**2*alpha**2
        qq = Kxx-2*ap-ax*Q+4*X*alpha**2
        Pkk = 2*alpha*a-qq*u*u+2*ax*u*Xk
        Pkl = -metric+2*alpha*b-qq*X+ax*(u*Xl+v*Xk)
        P = u*(v*Pkk-u*Pkl)
        Tphi = (C-alpha*Q)*u*u-2*alpha*u*Xk
        Tm = signal**2
        hp = -h*h-(Tphi+Tm)/2
        Z = alpha*X*u
        Zp = (ax*Xk+ap*u)*X*u+alpha*(Xk*u+X*a)
        assert hp-Zp+(h-Z)**2 == alpha*u*u*(j*u-h*v)-(P+Tm)/2


def sphere():
    # y=tan(tau), r=1/a, d/dlambda=r^2 d/dtau.
    for i in range(-100, 101):
        y = F(i, 101)
        H = 2*y/(1+y*y)
        r = (1-y*y)/(2*(1+y*y))
        Hdot = 4*r*r
        assert Hdot == 1-H*H
        g, gt = 7*H/4, 7*Hdot/4
        h = r*H-y*r*r
        hp = r*r*(4*r*r-H*H-(1+y*y)*r*r+2*y*H*r)
        assert -2*(hp+h*h) == -6*r**4
        z = r*H/8-y*r*r
        zp = r*r*((4*r*r-H*H)/8-(1+y*y)*r*r+2*y*H*r)
        source = 7*H*y*r**3/4
        # Homogeneous signal and prearranged local signal, respectively.
        for rho, pressure, N in [
            (r**6/2, r**6/2, Hdot/4+7*H*H/32-r**6),
            (3*r*r/8, -r*r/8, 3*Hdot/16+7*H*H/32),
        ]:
            k0 = -2*Hdot-3*H*H-r*r-pressure
            k1 = -2*Hdot+2*r*r-3*H*g-rho-pressure
            k2 = 4*N-k1+gt-6*H*g-3*g*g/2
            assert k1-k0+3*H*g+rho == 3*(H*H+r*r)
            assert k0+pressure == -2*Hdot-3*H*H-r*r
            assert k1+k2-gt+6*H*g+3*g*g/2 == 4*N
            assert k1+gt+4*H*g-g*g/2 == N >= F(3, 16)
            assert zp+z*z == source-(N+rho+pressure)*r*r/2
    # Integrated square = 7/8 - 71*pi/256. The upper bound pi < 22/7 suffices.
    assert F(7, 8)-F(71, 256)*F(22, 7) > 0


def local_signal():
    eps = F(1, 8)
    # Matter trace wrt conformal metric: -eps+3eps = 2eps.
    pressure = eps-(2*eps/2+eps)
    density = eps+(2*eps/2+eps)
    assert density == 3*eps and pressure == -eps
    width = F(1, 20)
    assert 1-width > F(3, 4)  # No signal at the first reading.
    assert F(1, 2)*(1-F(1, 3))*width/2 == F(1, 120)
    assert F(22, 7)/2 - 1 < 1  # Disjoint futures after the reading.
    assert F(1, 2)+1 < F(31, 20)  # pi > 3.1 keeps the triangle off both poles.


def closed_modes():
    """Verify both boundary terms and the regular phase variable of 0.31."""
    rng = Random(310032)
    for i in range(320):
        H, B, z, zd, q, qd, Id = (F(rng.randint(-20, 20), 13) for _ in range(7))
        m = (i % 8)*(i % 8 + 2)-3
        if m == 0:  # dipole, no curvature mode
            continue
        if i % 3 == 0:
            B = 0
        r = F(1+i%23, 23)
        J = r**6/100
        I = J*(1+F(i%11, 1000))
        Jd = -6*H*J
        Bd = r*r+H*B-B*B-J
        if m > 0:
            delta = I+m*B**2
            dd = Id+2*m*B*Bd
            kinetic = m*I/delta
            potential = m*((H*B+Bd+r*r)*delta-B*dd)/delta**2-1
            assert potential/kinetic == J/I-F(1, m)+(2*Bd-B*Id/I)/delta
            lapse = m*(B*zd-r*r*z)/delta
            reduced = m*(zd-B*lapse)**2+I*lapse**2+m*r*r*(z*z+2*z*lapse)
            boundary = m*m*r*r*(2*B*z*zd/delta+((Bd+H*B)/delta-B*dd/delta**2)*z*z)
            assert reduced == kinetic*zd**2-m*r*r*potential*z*z+boundary
        # First-order form, divided by a*m. Do not divide by Theta or Delta.
        Q, Qd = z-B*q, zd-Bd*q-B*qd
        before = 2*q*zd-r*r*q*q+z*z-m*r*r*(B*q-z)**2/I
        after = 2*q*(Qd+B*Q)-J*q*q+(1-m*r*r/I)*Q*Q
        assert before-after == (Bd+H*B)*q*q+2*B*q*qd
        omega2 = m*r*r*J/I+r*r-2*J+8*H*B-2*B**2
        shifted = (Qd+B*Q)**2+(J-m*r*r*J/I)*Q**2
        assert shifted == Qd**2-omega2*Q**2+(Bd+H*B-B*Jd/J)*Q**2+2*B*Q*Qd
    # Worst bounds for the new profile and the previous one at eta=.735.
    assert F(198, 100)-F(1, 6) > 0 and F(100, 101)-F(1, 5) > 0
    assert F(2, 5)-F(1, 5)-142/(20+F(1, 40)) < 0


if __name__ == '__main__':
    null_symbol()
    sphere()
    local_signal()
    closed_modes()
    print('Spherical KGB identity, both sources, local reading and mode actions checked.')
