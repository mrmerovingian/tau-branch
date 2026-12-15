"""Numerical checks of the leading free primitive on the analytic vacuum map.

Requires mpmath. This neither evolves the coupled PDE nor certifies its
remainder. It checks the asymptotic coefficients, including the proper-time
measure, independently of the geometric and Volterra proofs.
"""
from mpmath import mp


def check():
    R = mp.mpf
    H = 1/mp.sqrt(7)
    M0 = R(3)/7
    edge = R(1)/10

    def bump(u):
        return mp.exp(-u*u/(1-u*u)) if abs(u) < 1 else R(0)

    I, J = [2*mp.quad(lambda u: bump(u)**p, [0, R('.75'), 1])
            for p in (1, 2)]

    def mass(A):
        return M0+10*J*(A/I)**2

    def f(r, M=M0):
        return 1-2*M/r-r*r/7

    def roots(M):
        a = mp.sqrt(R(7)/3)
        theta = mp.acos(-3*M/a)/3
        c = 2*a*mp.cos(theta)
        b = 2*a*mp.cos(theta-2*mp.pi/3)
        return [(z, 1/(1/z-3*z/7)) for z in (b, c, -b-c)]

    def tortoise(r, table):
        return mp.fsum(w*mp.log(abs(r-z)) for z, w in table)

    background = roots(M0)
    origin = tortoise(R('1.5'), background)

    def x0(r):
        return tortoise(r, background)-origin

    eta = -5*x0(R(5))/28
    assert abs(eta-(14*mp.log(3)-19*mp.log(2))/16) < R('1e-55')
    e = mp.findroot(lambda r: x0(r)-edge, (R('1.5'), R('1.52')))

    def gap(A):
        table = roots(mass(A))
        return tortoise(e, table)+2*eta*table[1][1]

    def ratio(A, r):
        return f(r)/f(r, mass(A))

    star = mp.findroot(gap, (R('.103'), R('.104')))
    nu = ratio(star, e)
    slope = mp.diff(gap, star)
    nu_delta = mp.diff(lambda a: ratio(a, e), star)/slope
    nu_x = f(e)*mp.diff(lambda r: ratio(star, r), e)
    coeff = 200*star*mp.exp(R('.75'))*mp.sqrt(nu)/I
    scale = 20*H**2*nu
    q_limit = scale/nu**2
    shift = nu_delta-nu_x/(2*nu)
    peak_limit = coeff*scale*mp.exp(-1-shift/20)/nu**4
    for name, number, reference, tol in (
            ('A_sh', star, '.1034242886205', '1e-12'),
            ('Delta_prime', slope, '-340.09645', '1e-4'),
            ('nu', nu, '9.70393823', '1e-7'),
            ('nu_Delta', nu_delta, '-4.80252', '1e-5'),
            ('nu_x/nu', nu_x/nu, '-.12632', '1e-5'),
            ('C_star', coeff, None, None),
            ('q_peak/Delta^2', q_limit, '.29443127', '1e-7'),
            ('peak coefficient', peak_limit, '.16477196', '1e-7')):
        if reference is not None:
            assert abs(number-R(reference)) < R(tol), (name, number)
        print(name, mp.nstr(number, 18))

    def trial(delta, order):
        # Invert the vacuum maps at the prescribed gap. A is not replaced
        # by its linear approximation in the numerical signal.
        A = mp.findroot(lambda a: gap(a)-delta, (star-R('.00001'), star))
        M = mass(A)
        table = roots(M)
        assert A < star and max(abs(f(z, M)) for z, _ in table) < R('1e-55')
        nodes = list(zip(*mp.gauss_quadrature(order, 'laguerre')))

        def front_depth(q):
            # x_M(1/q) with its logarithmic divergences cancelled.
            x = mp.fsum(w*mp.log1p(-z*q) for z, w in table)
            target = x-2*eta*table[1][1]
            r = e
            for _ in range(5):
                r -= f(r, M)*(tortoise(r, table)-target)
            assert abs(tortoise(r, table)-target) < R('1e-45')
            return edge-x0(r)

        def density(y):
            # Free source in the x0 label, including the proper-length
            # Jacobian for this mass on the analytic vacuum continuation.
            r = e
            for _ in range(3):
                r -= f(r)*(x0(r)-edge+y)
            assert abs(x0(r)-edge+y) < R('1e-36')
            return 10*A/I*bump(1-10*y)*mp.sqrt(f(r)/f(r, M))

        def primitive(y):
            # Integrate the original bump, not its edge expansion. Resolve
            # the narrow endpoint layer with 1/z=1/y+20t, t in [0,inf).
            total = R(0)
            for t, w in nodes:
                z = y/(1+20*y*t)
                total += w*mp.exp(t)*density(z)*20*z*z
            return total

        Y = front_depth(R(0))
        p0 = primitive(Y)
        power = (mp.log(p0/primitive(Y/2))-1/(20*Y))/mp.log(2)
        measured_shift = 1/Y-nu/delta

        def B(q):
            return H**2-q*q+2*M*q**3

        def signal(q):
            y = front_depth(q)
            return q*primitive(y) if y > 0 else R(0)

        def stationarity(v):
            q = v*delta**2
            y = front_depth(q)
            assert y > 0
            # dy/dq=-1/(B nu(A,x0)); compute the local foot separately.
            r = e
            for _ in range(4):
                r -= f(r)*(x0(r)-edge+y)
            return 1-q*density(y)/(primitive(y)*B(q)*ratio(A, r))

        peak_q = mp.findroot(stationarity, (R('.15'), R('.45')),
                             tol=R('1e-28'))
        q = peak_q*delta**2
        maximum = signal(q)
        assert maximum > max(signal(q*R('.9')), signal(q*R('1.1')))
        peak = maximum/(delta**4*mp.exp(-nu/(20*delta)))
        base = Y**4*mp.exp(-1/(20*Y))
        errors = [abs(power/2-1), abs(measured_shift-shift),
                  abs(p0/(Y*Y*mp.exp(-1/(20*Y))*coeff)-1),
                  abs(peak_q/q_limit-1), abs(peak/peak_limit-1),
                  abs(maximum/(base*coeff*scale/mp.e)-1)]
        lp = []
        for p in (1, 2, 4):
            # d tau = -dq/(q sqrt(B)). Integrate numerically at
            # q=t Delta^2/(3p), without inserting the predicted profile.
            integral = R(0)
            for t, w in nodes:
                v = t*delta**2/(3*p)
                assert B(v) > 0
                integral += w*mp.exp(t)*(signal(v)/base)**p/(t*mp.sqrt(B(v)))
            norm = integral**(R(1)/p)
            limit = coeff*scale*(mp.gamma(p)/H)**(R(1)/p)/p
            lp.append(norm/limit)
            errors.append(abs(norm/limit-1))
        print('Delta', mp.nstr(delta, 3), 'order', order,
              'power, q ratio, peak, Lp/limit',
              ', '.join(mp.nstr(z, 11) for z in (power, peak_q, peak, *lp)))
        return errors

    coarse = trial(R('1e-4'), 16)
    fine = trial(R('1e-7'), 16)
    repeat = trial(R('1e-7'), 24)
    assert max(coarse) < R('.02')
    assert max(fine) < R('.00002')
    assert all(b < a/500 for a, b in zip(coarse, fine))
    assert max(abs(a-b) for a, b in zip(fine, repeat)) < R('1e-18')


if __name__ == '__main__':
    with mp.workdps(70):
        check()
