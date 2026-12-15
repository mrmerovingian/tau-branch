"""Independent checks of the closed FLRW transition.

The certificate for the time bracket and expansion signs uses fractions.
The table comparison is numerical. Three-stage Gauss collocation evolves
log amplitude and phase, independently of the Cartesian RK4 generator.
"""
import csv
from fractions import Fraction as F
from math import cos, exp, fsum, pi, sin, sqrt, tan, tanh
from pathlib import Path

DATA = Path(__file__).resolve().parents[1] / "data"


def bounds():
    # r=e^l cos(theta), B=e^l sin(theta). Before the first zero B>=0
    # and r decreases, so .99 u <= theta <= u + integral p.
    pi_lo, pi_hi = F("3.14159"), F("3.14160")
    a, q = F(".99"), F(".65")
    assert F("1.25") + F(".6")**2/4 + q*F(".35") < pi_lo/2
    # Bounds on p sin(2 theta) over four subintervals. If theta has
    # not reached pi/2 yet, sin(2 theta)=sin(z) with z in [0,pi/2].
    lower = a*F("1.46")
    for l, u, claim in ((".25", ".5", ".46"), (".8", ".9", ".81"),
                        (".9", "1", ".59"), ("1", "1.05", ".45")):
        l, u, claim = map(F, (l, u, claim))
        theta_hi = u + min(u, F(".6"))**2/4 + q*max(F(0), u-F(".75"))
        z = min(2*a*l, pi_lo-2*theta_hi)
        assert 0 < z < pi_lo/2 and z-z**3/6 > claim
        lower += claim*((u*u-l*l)/4 if u <= F(".5") else q*(u-l))
    assert lower == F("1.5725875") and lower > pi_hi/2
    assert F("1.46") + F(".1") < pi_lo/2  # no pole on the full ray

    # H/r=tan(theta)+p on the positive half, cot(xi)=tan(eta-.10).
    # At eta=-.70, p=0. At -.45, use tan(theta)>=theta and
    # tan(z)<=z/(1-z^2/2) for z=.55. On the future half p>=0.
    assert F(".70") + F(".6")**2/4 < F(".80")
    z = F(".55")
    assert a*F(".45")+F(".225") > z/(1-z*z/2)
    for u in (F(".45"), F(".85")):
        assert a*u > u-F(".10") > 0


def step_profile(z):
    if z <= 0 or z >= 1:
        return float(z >= 1), 0.
    y = (1+tanh((1/(1-z)-1/z)/2))/2
    return y, y*(1-y)*(z**-2+(1-z)**-2)


def p_dp(u):
    s, ds = step_profile(10*u-5)
    t, dt = step_profile(20*u-15)
    v, dv = step_profile(20*u-21)
    return (.5*u*(1-s) + .65*t*(1-v),
            .5*(1-s)-5*u*ds + 13*(dt*(1-v)-t*dv))


def speed2(u):
    s = step_profile(100*u-61)[0]
    t = step_profile(100*u-73)[0]
    v = step_profile((100*u-111)/7)[0]
    return 100/(100+1-s+t*(1-v))


g = sqrt(15)
POINTS = (.5-g/10, .5, .5+g/10)
WEIGHTS = (5/18, 4/9, 5/18)
MATRIX = ((5/36, 2/9-g/15, 5/36-g/30),
          (5/36+g/24, 2/9, 5/36-g/24),
          (5/36+g/30, 2/9+g/15, 5/36))


def rhs(u, lg, angle):
    p, dp = p_dp(u)
    rho = exp(lg)
    c, s = cos(angle), sin(angle)
    r, b = rho*c, rho*s
    h = b+p*r
    d = .01*r**4
    # ANEC via a half integral, the two ray expansions, and the local
    # stress 2(r^2+r*r'') = 2r^2(p^2-p'+.01r^4), respectively.
    return (p*(s*s-c*c)-d*c*s, 1+2*p*c*s-d*c*c, sqrt(.02)*r*r,
            2*(r*r-h*h),
            -2*((h-r*tan(u-.1))**2+(h-r*tan(u+.1))**2),
            4*r*r*(p*p-dp+d))


def advance(u, state, h):
    nodes = [u+c*h for c in POINTS]
    stages = [rhs(t, *state[:2]) for t in nodes]
    for _ in range(10):
        new = []
        for t, row in zip(nodes, MATRIX):
            y = [state[j]+h*fsum(w*k[j] for w, k in zip(row, stages))
                 for j in (0, 1)]
            new.append(rhs(t, *y))
        if new == stages:
            break
        stages = new
    else:
        raise AssertionError("Gauss stage iteration failed")
    return tuple(y+h*fsum(w*k[j] for w, k in zip(WEIGHTS, stages))
                 for j, y in enumerate(state))


def integrate(n):
    assert n % 500 == 0
    y = (0.,)*6
    table = []
    invariant = None
    for i in range(2*n):
        u = i/n
        if i % (n//500) == 0 and u <= 1.24:
            table.append(y)
        if u >= 1.10:
            r = exp(y[0])*cos(y[1])
            val = exp(2*y[0])-r**6/300
            if invariant is None:
                invariant = val
            assert abs(val-invariant) < 2e-12
        after = advance(u, y, 1/n)
        assert y[1] < after[1]
        if after[1] >= pi/2:
            lo, hi = 0., 1/n
            for _ in range(44):
                mid = (lo+hi)/2
                if advance(u, y, mid)[1] < pi/2:
                    lo = mid
                else:
                    hi = mid
            lg, angle, psi, half, optical, stress = advance(u, y, hi)
            assert abs(angle-pi/2) < 1e-14 and 1.25 < u+hi < 1.46
            assert abs(exp(2*lg)-invariant) < 2e-12
            assert abs(2*half-optical) < 2e-11 and optical < 0
            assert abs(stress-optical) < 2e-10
            return table, (u+hi, exp(lg), psi, optical)
        y = after
    raise AssertionError("no conformal endpoint")


def read(name):
    with (DATA/(name+".csv")).open(newline="") as stream:
        src = csv.reader(stream)
        return next(src), [tuple(map(float, line)) for line in src]


def main():
    bounds()
    coarse, end0 = integrate(2000)
    table, end = integrate(4000)
    assert max(abs(a-b) for a, b in zip(end0, end)) < 1e-10
    assert len(coarse) == len(table) == 621
    fields, rows = read("transition")
    assert fields == "eta r Theta H xi R minus plus theta cs2 psi g N half_integral".split()
    assert len(rows) == 1241
    err = 0.
    signs = {-350: (1, -1), -225: (-1, -1), 225: (1, 1), 425: (1, 1)}
    for k, row in enumerate(rows, -620):
        eta = k/500
        lg, angle, psi, half = table[abs(k)][:4]
        orient = 1 if k >= 0 else -1
        r = exp(lg)*cos(angle)
        b = orient*exp(lg)*sin(angle)
        h = b+orient*p_dp(abs(eta))[0]*r
        xi = pi/2+.1-eta
        minus, plus = h*sin(xi)-r*cos(xi), h*sin(xi)+r*cos(xi)
        if k in signs:
            assert tuple(1 if z > 0 else -1 if z < 0 else 0
                         for z in (minus, plus)) == signs[k]
            print(f"eta={eta:+.2f}  minus={minus:+.9f} plus={plus:+.9f}")
        expected = (eta, r, b, h, xi, sin(xi)/r, minus, plus, orient*angle,
                    speed2(abs(eta)), orient*psi, 2*(h-b), .02*r**6, orient*half)
        # The auxiliary B is Theta itself. Verify the action independently
        # of the projection into CSV, including regions of exact decoupling.
        theta_phys, gmix = row[2], row[11]
        C = -orient*p_dp(abs(eta))[0]
        dot_theta = r*((1-.01*r**4)*r - C*theta_phys)
        assert abs(theta_phys - h - C*r) < 3e-10
        assert abs(2*(r*r+h*theta_phys-theta_phys**2-dot_theta) - row[12]) < 3e-10
        if not C:
            assert gmix == 0 and theta_phys == row[3]
        assert len(row) == len(fields) and r > 0 and 0 < xi < pi
        for field, val, ref in zip(fields, row, expected):
            assert abs(val-ref) < 3e-10, (eta, field, val, ref)
            err = max(err, abs(val-ref))
    fields, rows = read("transition-ends")
    assert fields == ["T", "Hinf", "psi_inf", "ANEC"]
    assert len(rows) == 1 and len(rows[0]) == 4
    for field, val, ref in zip(fields, rows[0], end):
        assert abs(val-ref) < 3e-10, (field, val, ref)
    print(f"1241 rows checked, largest absolute difference {err:.3g}")
    print(", ".join(f"{key}={z:.14g}" for key, z in zip(fields, end)))


if __name__ == "__main__":
    main()
