"""Три независимые проверки обратного влияния. См. notes/stability.md.

1. Однородная проекция энергии волны и два горизонта.
2. Нелинейная нулевая связь в пыли на одном входящем луче.
3. Проникающий поток и пересечение двух оболочек у горизонта.
Единицы G=c=R_b=1. Нет подгонки по результатам детектора.
"""
import csv
from math import exp, fsum, log, log1p, pi, sqrt

from bit import DATA, DELTA, KAPPA, SOURCE, DETECTOR, inverse_time, pulse, scale

D = 8*pi/(3*KAPPA*DELTA**4) * (13/6*21.1**2 + 4/3*2.18*507)
E_MAX = 1e-5
CHI, NOISE = 0.01, 1e-7
B0, V_SCALE, POWER = 1e-10, 10, 4


def simpson(fun, end, n):
    assert n % 2 == 0
    step = end/n
    return step/3 * fsum([fun(0), fun(end)] +
                         [(4 if j % 2 else 2)*fun(j*step) for j in range(1, n)])


def profile(z):
    if abs(z) >= 1:
        return 0., 0., 0.
    t, f = 1/(1-z*z), pulse(z)
    return f, -2*z*t*t*f, 2*t*t*(2*t*t-6*t+3)*f


I = 2*simpson(lambda z: profile(z)[1]**2, 1, 4096)
C = 8*pi*I/(KAPPA*DELTA)


def bisect(fn, lo, hi):
    increasing = fn(lo) < 0
    assert (fn(hi) > 0) == increasing
    for _ in range(56):
        mid = (lo+hi)/2
        if (fn(mid) < 0) == increasing:
            lo = mid
        else:
            hi = mid
    return (lo+hi)/2


def metric(y, e):
    return 1-KAPPA*(1/y+e/y**2)*(1-1/y**3-e/y**4)


def gravity(y, e):
    return KAPPA/2 * (4/y**5-1/y**2 + e*(10/y**6-2/y**3) + 6*e*e/y**7)


def radius_shift(y0, e):
    # Разделённая разность f_0, чтобы избежать потери точности при e << 1.
    y = y0
    for _ in range(8):
        slope = 1/(y*y0) - (y+y0)*(y*y+y0*y0)/(y*y0)**4
        shift = e*(y**-2-2*y**-5-e*y**-6)/slope
        y = y0+shift
    return shift


def conformal(y, e, b, n=256):
    # t=b+z² снимает корневую особенность при отскоке.
    def integrand(z):
        t = b+z*z
        return 2*t*t / sqrt(KAPPA*(t+e)*((t+b)*(t*t+b*b)-1))
    return simpson(integrand, sqrt(y-b), n)


def scattering_norm(e=E_MAX):
    a = 2
    integral = (1/(2*a**2)-1/a**5 + 2*e/(3*a**3)
                + 14*e/(6*a**6) + 4*e*e/(3*a**7))
    return DELTA * 2.4 * KAPPA/2 * integral


def window(noise=NOISE, chi=CHI, edge=0., kernel=0.):
    """Погрешности данных и оператора заданы сверху независимо."""
    m = scattering_norm()+kernel
    if edge+2*m >= 1:
        return float('inf'), 0.
    margin = 1-(edge+m)/(1-m)
    return DETECTOR*noise/margin, min(sqrt(chi/D), sqrt(E_MAX/C))


def power_crossing(g):
    return bisect(lambda v: log(B0)+2*g*v-POWER*log1p(v/V_SCALE), 0, 1000)


MINIMUM = 4**(1/3)
Y0 = bisect(lambda y: metric(y, 0.), 1, MINIMUM)
VH = 1+conformal(Y0, 0., 1.)


def averaged(alpha, n=256):
    e = C*alpha**2
    if not 0 <= e <= E_MAX:
        raise ValueError("Амплитуда вне исследованного диапазона")
    b = bisect(lambda t: t**4-t-e, 1, 2) if e else 1.
    inner = bisect(lambda y: metric(y, e), b, MINIMUM)
    outer = bisect(lambda y: metric(y, e), MINIMUM, 4)
    def time(y):
        return conformal(y, e, b, n)
    def radius(t):
        return bisect(lambda y: time(y)-t, b, 4)
    g = gravity(inner, e)
    entry, front, peak = map(radius, (SOURCE, 1-DELTA, 1.))
    assert time(outer) < 2*SOURCE-DELTA-1 and 2 < front < peak < 2.4
    assert abs(inner-Y0-radius_shift(Y0, e)) < 6e-15
    lower, upper = window()
    return dict(alpha=alpha, e=e, energy_i=e/entry, stress_max_bound=D*alpha**2,
                bounce_shift=e/(b**3+b**2+b), inner=inner, outer=outer,
                inner_shift=radius_shift(Y0, e), g=g, sigma_min=2*g, eta_inner=time(inner),
                eta_outer=time(outer), eta_meet=(1+time(inner))/2, front=front, peak=peak,
                detector_lower=alpha*(1-scattering_norm()/(1-scattering_norm()))/DETECTOR,
                inside_window=int(lower < alpha <= upper), power_crossing=power_crossing(g))


def focus(alpha, n, sign=1):
    """Один луч V=V_h. Решаем для h=r/r_0−1, а не для разности двух радиусов."""
    def geometry(U, x):
        u = (VH-U)/2
        a = scale(x)
        beta = sqrt(KAPPA)*x/a**2
        return u, a, beta, (beta-1/u)/2

    def deriv(U, state):
        x, h, hp = state
        u, a, beta, ratio = geometry(U, x)
        f, df, ddf = profile(U/DELTA)
        psi, dp, ddp = sign*alpha*f, sign*alpha*df/DELTA, sign*alpha*ddf/DELTA**2
        if 1+h <= 0:
            raise ValueError("Каустика")
        source = 2*dp**2 - psi*(ddp-beta*dp) - 2*psi*dp*(ratio+hp/(1+h))
        return .75*sqrt(KAPPA)*a, hp, hp/u-4*pi*source/(3*(a*u)**2*(1+h))

    state = inverse_time((VH-DELTA)/2), 0., 0.
    step = 2*DELTA/n
    minimum = 1.
    for j in range(n):
        U = -DELTA+j*step
        def advance(k, fraction):
            return [v+step*fraction*p for v, p in zip(state, k)]
        a = deriv(U, state)
        b = deriv(U+step/2, advance(a, .5))
        c = deriv(U+step/2, advance(b, .5))
        d = deriv(U+step, advance(c, 1))
        state = advance([w+2*y+2*z+t for w, y, z, t in zip(a, b, c, d)], 1/6)
        x, h, hp = state
        ratio = geometry(U+step, x)[3]
        assert ratio < 0
        relative = hp/((1+h)*ratio)
        minimum = min(minimum, 1+relative)
    return dict(alpha=alpha, sign=sign, steps=n, radius_fraction=h,
                expansion_fraction=relative, min_expansion_ratio=minimum)


def collision(fb, jin, jout):
    """Скачки геометрической массы внешних оболочек заданы независимо от бита."""
    y = bisect(lambda r: metric(r, 0)-fb, Y0, MINIMUM)
    mb = y*(1-fb)/2
    dm = -2*jin*jout/(y*fb)
    fa = 1-2*(mb+jin+jout+dm)/y
    return dict(F_B=fb, y=y, j_in=jin, j_out=jout, delta_m=dm,
                delta_m_over_m=dm/mb, F_A=fa, allowed_static=int(fa >= 1-KAPPA*y*y/4))


def save(name, rows):
    with (DATA/name).open('w', encoding='utf-8', newline='') as out:
        writer = csv.DictWriter(out, list(rows[0]), lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)


if __name__ == '__main__':
    lower, upper = window()
    print('I, C, D, m', I, C, D, scattering_norm())
    print('α', lower, upper, 'ν_max', upper*NOISE/lower)
    results = [averaged(a) for a in (0., 1e-8, 1e-7, lower, 1e-6, upper, 1e-5, 1e-4)]
    print(results[4])
    print('Энергия на границах', results[3]['energy_i'], results[5]['energy_i'])
    save('stability.csv', results)
    constraints = [focus(a, n, sign) for a in (0., 1e-6, upper, 1e-5, 1e-4)
                   for sign in (1, -1) for n in (64, 128, 256, 512, 1024)]
    print(constraints[14])
    save('focusing.csv', constraints)
    save('shells.csv', [collision(-10.**(-p), 1e-6, 1e-6) for p in (8, 10, 12)])
