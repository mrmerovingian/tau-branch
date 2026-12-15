"""Exact checks of the late radial Green kernel and the 0.29 gradient bound.

The input sign d_U Psi >= 0 follows analytically from the incoming strip.
No sampled ray, transfer matrix, numerical differentiation or model import.
"""
from fractions import Fraction as F
from math import comb


def kernel():
    # d = D/D_*, r = (x-y)/D_* . The interior of G is homogeneous
    # of degree 0. Entries are coefficients of d**i r**j in 4G.
    terms = {(1, 0): 1, (-1, 0): 1, (-1, 2): -1}
    wave, edge = {}, {}
    for (i, j), c in terms.items():
        # (d_dd - d_rr - 2/d**2) G = 0.
        wave[i-2, j] = wave.get((i-2, j), 0) + (i*(i-1)-2)*c
        if j >= 2:
            wave[i, j-2] = wave.get((i, j-2), 0) - j*(j-1)*c
        # G(d,+/-(1-d)) = 1/2 fixes the characteristic jumps.
        assert j % 2 == 0
        for k in range(j+1):
            edge[i+k] = edge.get(i+k, 0) + c*comb(j, k)*(-1)**k
    assert not any(wave.values())
    assert {j: v for j, v in edge.items() if v} == {0: 2}

    # Interior kernels P = lim -D*d_tau_* G at fixed D,x,y, Q = lim D*G/D_*.
    # The two moving endpoints contribute D/2 times bounded data.
    # D*d_{D_*} = -d (d*d_d + r*d_r). Set h=(x-w)/D_*, r=h-1.
    p, q = [F(0)]*3, [F(0)]*3
    for (i, j), c in terms.items():
        assert i >= -1
        if i == -1:
            for k in range(j+1):
                a = F(c*comb(j, k)*(-1)**(j-k), 4)
                p[k] -= (i+j)*a
                q[k] += a
    # d_tau = d_y + 2*d_U. Integration by parts gives P + d_h Q
    # multiplying Psi and 2*D_* Q multiplying d_U Psi.
    assert q[0] == 0 and sum(a*2**k for k, a in enumerate(q)) == 0
    first = [p[0]+q[1], p[1]+2*q[2], p[2]]
    second = [2*a for a in q]
    assert first == [1, -1, F(1, 4)]
    assert second == [0, 1, F(-1, 2)]


def exp_negative(x):
    """Alternating bounds on exp(-x) with rational endpoints."""
    assert 0 < x < 1
    term = total = F(1)
    for i in range(1, 13):
        term *= -x/i
        total += term
    return total-term, total


def gradient():
    h, eta, xd = 40, F(1, 4096), F(1, 50)
    e_lo, e_hi = exp_negative(F(4, 5))
    d_lo, d_hi = e_lo/h, e_hi/h
    assert 1/d_lo < 90
    # X'(v) = (1+x_T) exp(v-v_c-.01), x_d < x_T < .071.
    delta = F(1, 50)
    assert (xd + F(3, 100) + delta)/exp_negative(delta/2)[0] < F(71, 1000)
    assert (1+xd)*exp_negative(delta/2+eta/2)[0] > 1
    slope = F(1072, 1000)
    assert (1+F(71, 1000))*exp_negative(delta/2-eta/2)[1] < slope
    xmin, xmax = F(84, 10000), F(9, 1000)
    assert xmin < xd-d_hi-slope*eta/2 < xd-d_lo+slope*eta/8 < xmax
    # The entire de Sitter triangle stays in the core. Its negative-y
    # slice after odd reflection is strictly ahead of the first front.
    assert xmax+d_hi < F(1, 10)
    assert d_hi-xmin < F(3, 1000) < F(19, 1000) < xmin+d_lo

    # L1 estimate of the nonnegative Volterra kernel up to t_d.
    # The spatial integral on [.2,.6] uses b >= .5 and b'(.2)=2.5.
    early = F(2, 5) + (1-F(1, 25))*F(5, 2)/F(1, 2)
    ramp = 1+2*delta
    expansion = h*(2/e_lo-1)
    norm = eta/2*(early+slope*(ramp+expansion))
    assert norm < F(19, 1000)
    field_cap = F(1000, 981)
    assert 1/(1-norm) < field_cap

    # A=(1-z/(2D_*))**2, B=z-z**2/(2D_*), 0<=z<=x-X(v0).
    # A'-A/x >= -(90+120), B'-B/x >= 1-z*(90+120)>0.
    z_max = F(264, 10**6)
    assert slope*eta < z_max < d_lo
    assert 1/xmin < 120 and 1-z_max*(90+120) > 0
    edge = F(5, 8)
    exponent = 1/(4*edge*(1-edge))-1
    assert exponent == F(1, 15)
    # Psi at the upper end >= exp(-1/15) >= 14/15.
    lower = (1-exponent) - z_max*(90+120)*field_cap
    conversion = h/F(5, 2)
    assert conversion == 16
    bound = conversion*lower/xmax
    assert bound > 1550
    return bound


def detector():
    # p=a_i. In r=a/a_i the integrand of 40 a_i Delta x is
    # 1/(r**2 sqrt(r**2+1)) = -d(sqrt(1+r**(-2)))/dr, from 1 to 2.
    root2_lo = F(1414213, 10**6)
    root5_hi = F(2236068, 10**6)
    assert root2_lo**2 < 2 and root5_hi**2 > 5
    speed = F(1, 2)  # square of the initial physical speed
    flight = (root2_lo-root5_hi/2)/40
    assert 1500*flight > F(11106, 1000) > 11
    # A finite radial tube with two finite exposure windows. The loss
    # relative to the point-to-point displacement is at most 2*(h+radius).
    h, radius = F(1, 80000), F(1, 100000)
    assert (F(71, 100)-40*radius)**2 > speed
    assert 80*h < F(1, 2)  # 1/2 < log 2
    assert 1500*(flight-2*(h+radius)) > F(1103, 100) > 11


if __name__ == '__main__':
    kernel()
    bound = gradient()
    detector()
    print(f'Exact kernel and cone checks passed. Reference gradient > {int(bound)}. '
          'Both asymptotic detector coefficients exceed 11.')
