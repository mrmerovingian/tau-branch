"""Dimensionless release experiment. Only the Python standard library is used."""
import csv
from fractions import Fraction as F
import json
from math import ceil, cos, erfc, exp, expm1, factorial, pi, sin, sqrt
from pathlib import Path

OUT = Path(__file__).resolve().parent
MODES = (.60, .70)
V0 = .01
BOX = dict(initial_y=.005, initial_speed=.002, relative_frequency=.003,
           max_drag=.005, release_bias=.003, release_jitter=.006,
           read_bias=.002, read_jitter=.003, max_acceleration_residual=.002,
           relative_gain=.01, zero_bias=.005)
NOISE, RUNS = .02, 32


def state(z, release, y0=1., v0=V0, frequency=1., drag=0.):
    """State and derivative. The same viscous drag acts in both stages."""
    s = min(z, release)
    w = sqrt(frequency**2 - drag**2)
    S, C = sin(w*s)/w, cos(w*s)
    y = exp(-drag*s)*(y0*C + (v0+drag*y0)*S)
    p = exp(-drag*s)*(v0*C - (frequency**2*y0 + drag*v0)*S)
    dt = z-s
    coast = -expm1(-2*drag*dt)/(2*drag) if drag else dt
    return y + p*coast, p*exp(-2*drag*dt)


def square_integral(s, v0):
    y, p = state(s, s, v0=v0)
    dt = 1-s
    return ((1+v0**2)*s/2 + (1-v0**2)*sin(2*s)/4 + v0*sin(s)**2
            + dt*y*y + dt**2*y*p + dt**3*p*p/3)


def critical(v0):
    lo, hi = 0., 1.
    for _ in range(60):
        mid = (lo+hi)/2
        if state(2., mid, v0=v0)[0] > 0:
            lo = mid
        else:
            hi = mid
    return (lo+hi)/2


def sensitivity(s):
    # Exact first derivatives of y(z_read), evaluated at the undamped nominal shot.
    y, p = state(s, s)
    t = 2-s
    return dict(release=-t*y, read=p, initial_y=cos(s)-t*sin(s),
                initial_speed=sin(s)+t*cos(s),
                frequency=s*p-V0*sin(s)-t*(sin(s)+s*y),
                drag=sin(s)-s*y+t*(-V0*sin(s)-s*p)-t*t*p)


def worst_margin(s0, direction):
    """Rational inward bound on signed response including all bounded errors."""
    # sign=+1 needs the smallest y, sign=-1 the largest y. See README.
    b = {k: F(str(v)) for k, v in BOX.items()}
    s = F(str(s0)) + direction*(b['release_bias']+b['release_jitter'])
    read = 2 + direction*(b['read_jitter']+b['read_bias'])
    v0 = F(str(V0))-direction*b['initial_speed']
    k = 1+direction*b['relative_frequency']
    g = F(0) if direction == 1 else b['max_drag']
    t = read-s
    # Rational Taylor polynomials. For exp(-x), cos(x) and sin(x)/x
    # at these corners the products / sums below have total error < 1e-15.
    x2 = (k*k-g*g)*s*s
    C = sum((-x2)**i/factorial(2*i) for i in range(10))
    S = s*sum((-x2)**i/factorial(2*i+1) for i in range(10))
    E = sum((-g*s)**i/factorial(i) for i in range(10))
    D = t*sum((-2*g*t)**i/factorial(i+1) for i in range(10))
    assert 0 < x2 < F('.52') and 0 <= 2*g*t < F('.015')
    def corner(y0):
        return direction*E*(y0*C+(v0+g*y0)*S+D*(v0*C-(k*k*y0+g*v0)*S))
    raw = min(corner(1-b['initial_y']), corner(1+b['initial_y']))-F('1e-15')
    max_time = 2+b['read_jitter']+b['read_bias']
    raw -= b['max_acceleration_residual']*max_time**2/2
    assert raw > 0
    measured = (1-b['relative_gain'])*raw-b['zero_bias']
    return (measured*10**6//1)/10**6


def check(s):
    # Independent Simpson rule on a uniform mesh containing both releases.
    m = 2000
    q = sum((1 if i in (0,m) else 4 if i%2 else 2)*state(i/m,s)[0]**2
            for i in range(m+1))/(3*m)
    assert abs(q-square_integral(s,V0)) < 2e-12
    for name, deriv in sensitivity(s).items():
        def probe(x):
            return state(2+x*(name=='read'),s+x*(name=='release'),
                         1+x*(name=='initial_y'),V0+x*(name=='initial_speed'),
                         1+x*(name=='frequency'),x*(name=='drag'))[0]
        assert abs((probe(1e-5)-probe(-1e-5))/2e-5-deriv) < 1e-8


def main():
    delta = critical(0.)
    limit = 1/sqrt(square_integral(delta,0.))
    assert abs(limit-1.16624192604733) < 2e-14
    result = dict(status="model_only", x=.5, G=2, initial_speed=V0,
                  read_time=2, critical_release=critical(V0),
                  r2_delta=delta, r2_limit=limit, bounds=BOX, modes=[])
    norms = []
    for s, sign in zip(MODES,(1,-1)):
        check(s)
        y, p = state(s,s)
        y2 = state(2,s)[0]
        norm = sqrt(square_integral(s,V0))
        norms.append(norm)
        margin = worst_margin(s,sign)
        assert 0 < margin < sign*y2 and abs(y2-state(1,s)[0]-p) < 1e-15
        result['modes'].append(dict(release=s, y_release=y, speed_release=p,
            y1=state(1,s)[0], y2=y2, free_zero=s-y/p, Q1=y2/2,
            integral_y2=norm**2, ratio=1/norm, derivatives=sensitivity(s),
            damped_y2=state(2,s,drag=BOX['max_drag'])[0],
            signed_margin=margin,
            uniform_error_for_ratio_below_limit=(limit*norm-1)/(limit+1)))
    result['uniform_error_to_order_ratios']=(norms[0]-norms[1])/(2+sum(norms))
    m = min(x['signed_margin'] for x in result['modes'])
    nmin = ceil((4*NOISE/m)**2)
    assert nmin <= RUNS
    result['readout'] = dict(independent_gaussian_sd=NOISE,runs_per_mode=RUNS,
        sufficient_runs_per_mode=nmin, signed_mean_threshold=2*NOISE/sqrt(RUNS),
        max_sd_at_four_se=m*sqrt(RUNS)/4,
        joint_pass_lower=1-erfc((m*sqrt(RUNS)/NOISE-2)/sqrt(2)))
    with (OUT/'trajectories.csv').open('w', newline='', encoding='utf-8') as file:
        rows = csv.writer(file,lineterminator='\n')
        rows.writerow('z y060 p060 y070 p070 y060_damped y070_damped'.split())
        for i in range(401):
            z=i/200
            row = [*state(z,.60),*state(z,.70),
                   *(state(z,s,drag=BOX['max_drag'])[0] for s in MODES)]
            rows.writerow([f'{z:.3f}',*(f'{x:.12f}' for x in row)])
    (OUT/'summary.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n',
                                    encoding='utf-8')


if __name__ == '__main__':
    main()
