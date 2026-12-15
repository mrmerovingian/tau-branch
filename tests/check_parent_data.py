"""Independent checks of the four parent-model CSV tables.

No generator is imported. Evolve physical H=-r' rather than Theta, use
extrapolated modified midpoint, integrate the spatial constraint for R*Gamma^2,
and find the conformal endpoint from the final conserved energy.
"""
from math import cos, sin, sqrt, tanh, fsum
from pathlib import Path
import csv


DATA = Path(__file__).resolve().parents[1]/"data"
ELL = 1/512
C0 = .01
XI0 = 1.13


def verify(name, header, expected):
    with (DATA/(name+".csv")).open(newline="") as stream:
        source = csv.reader(stream)
        keys = next(source)
        assert keys == header.split(), (name, keys)
        rows = [list(map(float, row)) for row in source]
    assert len(rows) == len(expected), (name, len(rows))
    error = 0.
    for i, (row, reference) in enumerate(zip(rows, expected)):
        assert len(row) == len(reference) == len(keys)
        for key, x, y in zip(keys, row, reference):
            delta = abs(x-y)/max(1., abs(y))
            assert delta < 4e-10, (name, i, key, x, y)
            if key == "margin":
                assert abs(x-y) < 1e-20
            error = max(delta, error)
    print(f"{name}: {len(rows)} rows, maximum scaled discrepancy {error:.3g}")


def step(z):
    if z <= 0 or z >= 1:
        return float(z >= 1), 0.
    value = (1+tanh(.5/(1-z)-.5/z))/2
    return value, value*(1-value)*(z**-2+(1-z)**-2)


def window(x, a, b, c, d):
    v1, d1 = step((x-a)/(b-a))
    v2, d2 = step((x-c)/(d-c))
    # The transitions do not overlap.
    return v1-v2, d1/(b-a)-d2/(d-c)


def mixing(t):
    first, a = window(-t, .04, .06, .12, .14)
    second, b = window(t, .23, .27, .52, .56)
    return 1.1*first-3.5*second, -1.1*a-3.5*b


def extrapolate(rhs, t, y, h):
    """Modified midpoint extrapolation in the squared step size."""
    old = []
    counts = (2, 4, 6, 8)
    for i, n in enumerate(counts):
        d = h/n
        u = y
        v = tuple(a+d*b for a, b in zip(u, rhs(t, u)))
        for j in range(1, n):
            dv = rhs(t+j*d, v)
            u, v = v, tuple(a+2*d*b for a, b in zip(u, dv))
        end = tuple(.5*(a+b+d*c) for a, b, c in zip(u, v, rhs(t+h, v)))
        line = [end]
        for k in range(1, i+1):
            scale = (n/counts[i-k])**2-1
            line.append(tuple(a+(a-b)/scale for a, b in zip(line[-1], old[k-1])))
        old = line
    return old[-1]


def history(n):
    # Eliminate Theta: r''=(C'+C^2-1+c*r^4)*r.
    def physical(t, y):
        r, h = y[:2]
        mix, dc = mixing(t)
        return (-h, r*(1-C0*r**4-dc-mix**2), sqrt(2*C0)*r**2, 1/r)

    def control(t, y):
        r, h = y
        return -h, r*(1-C0*r**4)

    dt = .001/n
    y = 1., 0., 0., 0.
    for i in range(200*n):
        y = extrapolate(physical, -i*dt, y, -dt)
    initial = y
    ref = y[:2]
    result = []
    for i in range(-200*n, 700*n+1):
        t = i*dt
        if i % n == 0:
            r, h, psi, cosmic = y
            xi = XI0-.2-t-3*ELL/16
            c, dc = mixing(t)
            w = window(-t, .02, .035, .15, .17)[0]+window(t, .20, .22, .57, .59)[0]
            theta = h+c*r
            rate = physical(t, y)[1]
            dtheta = rate+dc*r-c*h
            assert abs(r*r+h*theta-theta**2-r*dtheta-C0*r**6) < 3e-13

            # Compute the quadratic spatial coefficient directly from
            # the reconstructed action using time derivatives in cosmic t.
            g, gd = -2*c*r, -2*r*(dc*r-c*h)
            k1 = -2*r*rate+2*r*r-3*h*g
            spatial = k1+gd+4*h*g-g*g/2
            assert abs(spatial-2*C0*r**6) < 2e-12 and spatial > 0
            if c:
                assert w == 1

            def light(state):
                inv, hubble = state[:2]
                x, z = hubble*sin(xi), inv*cos(xi)
                return inv, hubble, xi, sin(xi)/inv, x-z, x+z

            result.append((t, *light(y), *light(ref), c, theta, 100/(100+w), psi, cosmic))
            assert xi > 0 and r > 0 and ref[0] > 0
            assert abs(ref[0]**2+ref[1]**2-C0*ref[0]**6/3
                       -(initial[0]**2+initial[1]**2-C0*initial[0]**6/3)) < 2e-11
        if i < 700*n:
            y = extrapolate(physical, t, y, dt)
            ref = extrapolate(control, t, ref, dt)
    assert len(result) == 901
    assert max(abs(x) for x in (result[200][1]-1, result[200][2],
                                result[200][-2], result[200][-1])) < 2e-10
    r, h = y[:2]
    assert h > 0 and r < .1
    energy = h*h+r*r-C0*r**6/3
    # C vanishes from here. H stays positive, so there is one first zero.
    count = 128
    delta = r/count
    tau = delta/3*fsum((1 if j in (0, count) else 2 if j % 2 == 0 else 4)
                       /sqrt(energy-(j*delta)**2+C0*(j*delta)**6/3)
                       for j in range(count+1))
    return initial, result, .7+tau, sqrt(energy)


def layer(initial, n):
    r, h = initial[:2]
    rb = sin(1.2)/r
    vac = 3*(r*r+h*h)-C0*r**6
    velocity = sqrt(2*C0)*r**3

    def material(y, gamma2):
        fall, fall_d = step((y-1)/.009)
        turn, turn_d = step((y-1.01)/.01)
        field_r = -.01*turn_d/rb
        p = velocity*(1-fall)
        pot = vac*step(1.5-2*turn)[0]
        assert p*field_r == 0
        return (p*p+gamma2*field_r**2)/2+pot, h*(1-fall), -h*fall_d/.009

    def constraint(y, value):
        # 2m=R(1+(HR)^2-Gamma^2), d(2m)/dR=rho R^2.
        R = y*rb
        density, H, dhdy = material(y, value[0]/R)
        return (rb*(1+R*R*(3*H**2-density))+2*R**3*H*dhdy,)

    values = []
    dy = .0001/n
    state = (rb*cos(1.2)**2,)
    for i in range(200*n+1):
        y = 1+i*dy
        R = rb*y
        gamma = sqrt(state[0]/R)
        density, H, _ = material(y, gamma**2)
        compact = 1+(H*R)**2-gamma**2
        assert 0 < compact < 1 and H*R-gamma < 0 < H*R+gamma
        if i % n == 0:
            values.append((y, R, compact*R, compact, gamma, H, density,
                           H*R-gamma, H*R+gamma))
        if i < 200*n:
            state = extrapolate(constraint, y, state, dy)
    # Different normalization of the null directions in the two tables.
    for s in (-1, 1):
        assert abs(h*sin(1.2)+s*r*cos(1.2)-r*values[0][7+(s==1)]) < 2e-15
    assert len(values) == 201 and values[-1][5:7] == (0., 0.)
    return values


def stations(t, h):
    assert 1 < h < 1.02
    centre = XI0-(t+.2)
    data = []
    for j in range(101):
        d = ELL*(100+j)/1600
        lo, hi = centre-ELL/4+2*d, centre
        assert lo <= hi
        # On the backward triangle of a stationary marker at the future
        # boundary the phase at time T-d spans [(centre-x)/ell,
        # (centre-x+2*d)/ell]. Its midpoint at x=(lo+hi)/2 equals 1/8.
        assert abs((centre-(lo+hi)/2+d)/ELL-1/8) < 1e-12
        # r(T-d)=Hinf sin(d)+c integral sin(d-s) r(T-s)^5 ds.
        # On this short interval r(T-s)<=Hinf*s by concavity.
        err_r = C0*h**5*d**7/42
        assert err_r < 2e-28
        data.append((d, t-d, lo, hi, 1/(h*sin(d)), d*ELL/50))
    return data


def main():
    prev = history(3)
    initial, table, t, h = history(6)
    assert max(abs(a-b) for line, old in zip(table, prev[1]) for a, b in zip(line, old)) < 1e-9
    surface = layer(initial, 4)
    coarse = layer(initial, 2)
    assert max(abs(a-b) for line, old in zip(surface, coarse) for a, b in zip(line, old)) < 1e-10
    mass2 = surface[-1][2]
    verify("parent", "eta r H xi R minus plus r0 H0 xi0 R0 minus0 plus0 C Theta cs2 psi t", table)
    verify("parent-layer", "ratio R mass2 compact Gamma H rho minus plus", surface)
    verify("parent-ends", "T Hinf Rb mass2 L", [(t, h, surface[0][1], mass2, 10*mass2)])
    verify("parent-station", "h eta lo hi a margin", stations(t, h))
    print(f"T={t:.13f}, Hinf={h:.13f}, 2M={mass2:.13f}")


if __name__ == "__main__":
    main()
