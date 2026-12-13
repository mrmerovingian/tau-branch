"""Pressure-law controls on homogeneous collapse and an exterior geodesic.

All clocks and the incident luminosity are common to the four laws. The two
local extensions instead have an exactly static, unilluminated past. No
outgoing scalar field or inhomogeneous interior is evolved here.
"""
import math

from transit import K, rk, save

POWERS = (2, 3, 4, 6)
M0 = K / 2
ENERGY = 1e-4
VA = 5.1238826357
R_START = 2.5
X_MAX = 12
WIDTH = .1
AMPLITUDES = (0., .2)


def metric(s, r, m):
    return 1 - 2*m/r + K/r**(1+s)


def half_gradient(s, r, m):
    return m/r**2 - (s+1)*K/(2*r**(s+2))


def root(fun, left, right):
    lo, hi = fun(left), fun(right)
    if lo == 0:
        return left
    if hi == 0:
        return right
    if lo * hi >= 0:
        raise ValueError("Missing sign change")
    for _ in range(55):
        mid = (left + right) / 2
        if fun(mid) * lo > 0:
            left = mid
        else:
            right = mid
    return (left + right) / 2


def horizons(s, m):
    """Minimum f, inner/outer radii, magnitude of inner surface gravity."""
    rmin = ((1+s)*K/(2*m))**(1/s)
    f = lambda r: metric(s, r, m)
    fmin = f(rmin)
    if fmin > 0:
        return fmin, None, None, None
    if fmin == 0:
        return fmin, rmin, rmin, 0.
    inner = root(f, (K/(2*m))**(1/s), rmin)
    outer = root(f, rmin, 2*m)
    return fmin, inner, outer, -half_gradient(s, inner, m)


# Fix one shape in the advanced time of the source, including for s=2.
G_REF = horizons(3, M0+ENERGY)[3]


def incident(x):
    """Exact integrated mass and L=dM/dv for the n=4 tail."""
    if x <= 0:
        return M0, 0.
    u = x / (1+x)
    m = M0 + ENERGY * u**5 * (21 - 35*u + 15*u*u)
    return m, 105 * ENERGY * G_REF * x**4 / (1+x)**8


def collapse(s, resolution):
    """Start on the inward branch and locate its turn without imposing it."""
    def rhs(t, z):
        r, p = z
        return p, K*((1+s)/r**s - 1)/(2*r*r)
    z = R_START, -math.sqrt(1 - metric(s, R_START, M0))
    h = 1 / resolution
    err = 0.
    turn = None
    for i in range(4*resolution):
        t = i*h
        end = rk(rhs, t, z, h)
        if z[1] < 0 <= end[1]:
            dt = root(lambda step: rk(rhs, t, z, step)[1], 0., h)
            r, _ = rk(rhs, t, z, dt)
            turn = (t+dt, r)
        z = end
        err = max(err, abs(z[1]**2 + metric(s, z[0], M0) - 1))
    if turn is None or z[0] < R_START:
        raise ArithmeticError("Collapse and re-expansion not resolved")
    return turn[0], turn[1], err


def illuminated(s, resolution):
    """Stop at the first loss of Gamma>0 or the common source cutoff."""
    def rhs(x, z):
        y, logb, gamma, tau, V = z
        b = math.exp(logb)
        m, lum = incident(x)
        return ((metric(s, y, m)-b*b)/(2*G_REF),
                half_gradient(s, y, m)/G_REF, -lum/(y*b*G_REF),
                b/G_REF, b/(y*G_REF))

    def record(x, z):
        y, logb, gamma, tau, V = z
        b = math.exp(logb)
        m, lum = incident(x)
        return dict(s=s, x=x, v=VA+x/G_REF, tau=tau, V=V, radius=y,
                    b=b, Gamma=gamma, mass=m, L=lum, I=2*lum/(b*y)**2)

    z = 1., 0., 1., 0., 1.
    path = []
    err = 0.
    exit_v = None
    for start, stop, count in ((-VA*G_REF, 0., 2*resolution),
                               (0., X_MAX, X_MAX*resolution)):
        h = (stop-start)/count
        for i in range(count):
            x = start + i*h
            stride = resolution // (128 if 0 <= x < 1 else 32)
            if i % stride == 0:
                path.append(record(x, z))
            end = rk(rhs, x, z, h)
            dt = h
            if end[2] <= 0:
                dt = root(lambda step: rk(rhs, x, z, step)[2], 0., h)
                end = rk(rhs, x, z, dt)
                exit_v = VA + (x+dt)/G_REF
            z = end
            b = math.exp(z[1])
            err = max(err, abs(metric(s, z[0], incident(x+dt)[0]) -
                               b*(2*z[2]-b)))
            if exit_v is not None:
                path.append(record(x+dt, z))
                return path, exit_v, err
    path.append(record(X_MAX, z))
    return path, exit_v, err


def extension(s, radius, amplitude, count):
    """Local post-horizon solution from a common static incoming chart."""
    def flux(t):
        q = t / WIDTH
        return amplitude * (4*q*(1-q))**4 if 0 < q < 1 else 0.

    def rhs(t, z):
        y, p, b, m = z
        a, F = half_gradient(s, y, m), flux(t)
        return p, -a-F/y, a, b*F

    z = radius, 1., 0., M0
    h = WIDTH/count
    rows = []
    for i in range(count+1):
        t = i*h
        if i % (count//40) == 0:
            y, p, b, m = z
            rows.append(dict(s=s, amplitude=amplitude, time=t, radius=y,
                             speed=p, b=b, Gamma=p+b, mass=m, F=flux(t),
                             m_ms=m-K/(2*y**s), I=2*flux(t)/y**2,
                             constraint=metric(s,y,m)-b*(2*p+b)))
        if i < count:
            z = rk(rhs, t, z, h)
    return rows


def run(s, resolution=4096):
    if resolution < 128 or resolution % 128:
        raise ValueError("Resolution must be a positive multiple of 128")
    turn, radius, err = collapse(s, resolution//4)
    f0, rm, rp, g0 = horizons(s, M0)
    fc, rc, _, gc = horizons(s, M0+ENERGY)
    path, exit_v, residual = illuminated(s, resolution)
    end = path[-1]
    summary = dict(s=s, kappa_crit=(1+s)**(1+1/s)/s, bounce_time=turn,
                   bounce_A=radius, bounce_accel=s*K/2, bounce_residual=err,
                   f_min=f0, inner=rm, outer=rp, g0=g0, f_min_final=fc,
                   yc=rc, gc=gc, exit_v=exit_v, v_end=end['v'],
                   y_end=end['radius'], gamma_end=end['Gamma'],
                   I_end=end['I'], tail_residual=residual)
    extensions = []
    if rm is not None and g0 > 0:
        for amplitude in AMPLITUDES:
            extensions += extension(s, rm, amplitude, 5*resolution//16)
    return summary, path, extensions


if __name__ == '__main__':
    results = [run(s) for s in POWERS]
    save('pressure.csv', [r[0] for r in results])
    save('pressure-paths.csv', [row for r in results for row in r[1]])
    save('pressure-extensions.csv', [row for r in results for row in r[2]])
    for s, _, _ in results:
        print(s['s'], s['inner'], s['outer'], s['exit_v'])
