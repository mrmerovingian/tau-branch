"""Bifurcation launches in notes/clock-orbits.md. Standard library only.

Exact signs and interval bounds use Fraction and integer square roots.
A separate RK4 integration in proper time checks the regular radial ODE.
"""

from fractions import Fraction as Q
from math import cosh, isqrt, log, sinh, tanh


SCALE = 10**17
PANELS = 8192
PAD = Q(3, 20)
DATA = {
    # q at label zero, signed direction of increasing r, surface gravity,
    # padded q interval, published (proper time, r, q, dr/dtau).
    1: (Q(41, 40), -1, Q(2, 7), (Q("1.0225"), Q("1.0275")), (
        ("0.39549003", "0.97735915", "1.02316534", "-0.11601904"),
        ("0.41027673", "0.97560976", "1.02500000", "-0.12060230"),
        ("0.42564941", "0.97371896", "1.02699037", "-0.12539700"),
    )),
    2: (Q(1, 5), 1, Q(5, 28), (Q(".18"), Q(".22")), (
        ("4.58994557", "4.68473787", "0.21345911", "1.52256943"),
        ("4.78840097", "5.00000000", "0.20000000", "1.65615734"),
        ("5.00495553", "5.37542334", "0.18603186", "1.81310181"),
    )),
}


def exp_bounds(x):
    """Bracket e^x for rational |x|<=3, using the ratio of successive terms."""
    assert abs(x) <= 3
    term = total = Q(1)
    for j in range(1, 55):
        term *= abs(x) / j
        total += term
    upper = total + term * abs(x) / (55 - abs(x))
    return (total, upper) if x >= 0 else (1 / upper, 1 / total)


def root_bounds(x):
    lower = isqrt(x.numerator * SCALE**2 // x.denominator)
    return Q(lower, SCALE), Q(lower + 1, SCALE)


def f(r):
    return 1 - 6 / (7*r) - r*r / 7


def W(r):
    # exp(20*x0(r)) for the real logarithm continued across either horizon.
    return abs(r - 1)**35 * (r + 3)**21 / (9**21 * abs(r - 2)**56)


def orbit_time(a, sign, base, label):
    # y=sqrt(|r-a|). exp(20*s(y)) increases from zero on each future orbit.
    target_lo, target_hi = exp_bounds(20 * label)
    left, right = 0, (SCALE // 5 if a == 1 else 2 * SCALE)

    def value(i):
        r = a + sign * Q(i, SCALE)**2
        return (W(base) / W(r))**sign

    assert value(right) > target_hi
    while right - left > 1:
        mid = (left + right) // 2
        test = value(mid)
        if test < target_lo:
            left = mid
        else:
            assert test > target_hi
            right = mid
    # At y_j=j*left/(N*SCALE), the integrand squared is the rational
    # 28*r/[(1+y_j^2)*(3+r)]. Round each positive Simpson ordinate down.
    n = PANELS
    den = (n * SCALE)**2
    weighted = 0
    for j in range(n + 1):
        t = (j * left)**2
        r_num = a * den + sign * t
        ordinate = isqrt(28 * r_num * den * SCALE**2 //
                         ((r_num + 3 * den) * (den + t)))
        weighted += (1 if j in (0, n) else 4 if j % 2 else 2) * ordinate
    y = Q(left, SCALE)
    lower_sum = weighted * y / (3 * n * SCALE)
    # On a complex disk of radius 1/2 the integrand has modulus <9.
    # Cauchy bounds its fourth derivative by 4!*9*2^4. The upper bound
    # also allows unit rounding per ordinate and a final interval of 1/SCALE.
    error = 3456 * y**5 / (180 * n**4)
    t_lo = lower_sum - error
    t_hi = lower_sum + error + (y + 9) / SCALE
    assert t_hi - t_lo < Q(3, 10**13)
    r_lo, r_hi = sorted(a + sign * Q(i, SCALE)**2 for i in (left, right))
    return (t_lo, t_hi), (r_lo, r_hi)


def rk4(a, end, steps=2048):
    """Solve r''=-M/r^2+H^2*r from r=a, r'=0, without the square root."""
    def acc(r):
        return (r - 3/r**2) / 7

    r, v, dt = float(a), 0., end / steps
    for _ in range(steps):
        x1, y1 = v, acc(r)
        x2, y2 = v + dt*y1/2, acc(r + dt*x1/2)
        x3, y3 = v + dt*y2/2, acc(r + dt*x2/2)
        x4, y4 = v + dt*y3, acc(r + dt*x3)
        r += dt * (x1 + 2*x2 + 2*x3 + x4) / 6
        v += dt * (y1 + 2*y2 + 2*y3 + y4) / 6
    return r, v


def check_launch(a):
    q0, sign, gravity, (qlo, qhi), table = DATA[a]
    base = 1 / q0
    assert -sign * gravity == Q(3, 7*a*a) - Q(a, 7)  # f'(a)/2
    # With X increasing rightward, eta=-gravity*x0(base) at either launch.
    # The exact identity W(base) * [(1+v)/(1-v)]^(10/gravity)=1 checks v.
    time = sign * log(float(W(base))) / 20
    eta = -sign * float(gravity) * time
    v = tanh(eta)
    assert eta > 0
    power = 10 / gravity
    assert power.denominator == 1
    for direction in (-1, 1):
        trial = Q(v) + direction * Q(1, 10**12)
        ratio = W(base) * ((1 + trial) / (1 - trial))**int(power)
        assert direction * (ratio - 1) > 0
    assert abs(cosh(eta)**2 - sinh(eta)**2 - 1) < 1e-13
    print(f"a={a} t={time:.12f} eta={eta:.12f} v_X={v:.12f} gamma={cosh(eta):.12f}")

    # The full padded interval lies inside the claimed radius strip.
    near, far = ((qlo, qhi) if a == 1 else (qhi, qlo))
    assert (W(base) / W(1/near))**sign < exp_bounds(-20 * PAD)[0]
    assert (W(base) / W(1/far))**sign > exp_bounds(20 * PAD)[1]
    assert Q(51, 50) < qlo < qhi < Q(33, 32) if a == 1 else 0 < qlo < qhi < Q(1, 4)
    for s, rounded in zip((-Q(1, 8), Q(0), Q(1, 8)), table):
        times, radii = orbit_time(a, sign, base, s)
        q_bounds = 1/radii[1], 1/radii[0]
        # -f is monotone on each of these short radial intervals.
        speeds = sorted(sign * b for r in radii for b in root_bounds(-f(r)))
        for interval, text in zip((times, radii, q_bounds, speeds), rounded):
            assert all(abs(Q(text) - x) < Q(5, 10**9) for x in interval)
        time = float(sum(times) / 2)
        r, vel = rk4(a, time)
        assert abs(r - float(radii[0])) < 2e-11
        assert abs(vel - float(speeds[0])) < 2e-11
        assert abs(vel*vel + f(r)) < 2e-11
        print(f"  s={str(s):>4} tau={time:.12f} r={r:.12f} dr/dtau={vel:.12f}")


def check_barrier():
    radius, z, c = Q(400, 409), Q(1, 80), Q(10, 21)
    assert -radius * f(radius) > z
    d = z + c * radius
    t = root_bounds(z / (c * radius))[0]
    # pi/2 < 11/7, atan(t) >= t-t^3/3 and sqrt(c*R*z)=c*R*t.
    upper = d / (c * root_bounds(c)[0]) * (Q(11, 7) - t + t**3/3 - c*radius*t/d)
    assert 0 < upper < Q("1.82")
    print(f"Future proper-time upper estimate {float(upper):.10f} < 1.82")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O.")
    check_launch(1)
    check_launch(2)
    check_barrier()
