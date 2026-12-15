"""Independent integration, reconstruction of the extremizers and finite enumeration."""
from csv import DictReader
from fractions import Fraction
from itertools import combinations
from math import exp, isclose, log, sqrt
from pathlib import Path

DATA = Path(__file__).resolve().parents[1] / 'data'
YEAR = 365.25*86400
E0 = 1.98847e33 * 29979245800**2
K = 1.26e38
TE = E0 / (K*YEAR*1e6)
LO, HI, AVG = 57/943, 1/4, 1/9
FRAC = (AVG-LO)/(HI-LO)


def close(x, y):
    assert isclose(float(x), float(y), rel_tol=3e-12, abs_tol=1e-24), (x, y)


def read(table):
    with (DATA/('growth-history'+table+'.csv')).open(encoding='utf-8') as f:
        return list(DictReader(f))


def duration(z):
    # Direct Simpson integration of dt/da, independent of the asinh formula.
    n = 4096
    da = (1/(1+z)-1/21)/n
    def integrand(i):
        a = 1/21 + da*i
        return sqrt(a/(.315+.685*a**3))
    total = integrand(0)+integrand(n)
    total += sum((4 if i%2 else 2)*integrand(i) for i in range(1,n))
    return da*total/3 * 3.085677581491367e19/67.4 / (YEAR*1e6)


def required_time(pre, x, mode, reverse=False):
    # Intervals in cumulative mass. Tag the first x as super-Eddington.
    # Assign high efficiency first in that interval, then at the very end.
    dm = pre-100
    if mode == 'constant':
        chunks = [(x, AVG, True), (1-x, AVG, False)]
    else:
        early, late = min(x,FRAC), max(0.,FRAC-x)
        chunks = [(early, HI, True), (x-early, LO, True),
                  (1-x-late, LO, False), (late, HI, False)]
    mass, rad, t, high_time = 100., 0., 0., 0.
    if reverse:
        assert x == 0
        chunks.reverse()
    for width, r, super_edd in chunks:
        assert width >= 0
        end = mass + dm*width
        tau = TE*r*log(end/mass)
        if super_edd:
            high_time += tau
        else:
            t += tau
        rad += r*(end-mass)
        mass = end
    close(mass, pre)
    close(rad/(rad+dm), .1)
    return t, high_time


def check_data():
    src = {r['case']:r for r in read('-source')}
    assert set(src) == {'D1120','M1120','D1342','K1342','K1342O','K1342G','K1007','K1007L'}
    assert [float(src[k]['N']) for k in ('D1120','D1342')] == [1.2e71,7e70]
    assert float(src['M1120']['mass']) == 1.9e9  # Marshall et al., v4
    assert [float(src[k]['logt']) for k in ('K1342','K1007','K1342G','K1007L')] == [5.64,4.14,4.69,4.09]
    rows = read('')
    expected = {(k, p) for k,r in src.items() for p in
                (['mid'] if r['N'] else ['mid','low','high'])}
    assert len(rows) == len(expected) == 18
    main = {}
    for row in rows:
        key, pt = row['case'], row['point']
        expected.remove((key,pt))
        s = src[key]
        z = float(s['z'])
        assert s['name'] == row['name'] and float(row['z']) == z
        m = float(s['mass']) if s['mass'] else 10**float(s['logM'])
        q = float(s['Q']) if s['Q'] else 10**float(s['logQ'])
        l = float(s['lum']) if s['lum'] else (10**float(s['logL']) if s['logL'] else 8.63e-11*q)
        n = float(s['N']) if s['N'] else q*YEAR*10**(
            float(s['logt']) + dict(low=-float(s['minus']), mid=0, high=float(s['plus']))[pt])
        for k,y in [('t_myr',duration(z)), ('mass',m), ('lum',l),
                    ('photons',n), ('c_ion',l/q), ('bright_myr',n/(q*YEAR*1e6))]:
            close(row[k], y)
        energy = n*l/q/E0
        pre = float(row['pre_mass'])
        close(pre+9*energy, m)
        close(row['f10'], 9*energy/(m-100))
        close(float(row['eps_clear'])*(m-100+energy), energy)
        close(float(row['seed_floor'])+energy/LO, m)
        close(float(row['lambda_start'])*K*pre, l)
        close(float(row['lambda_now'])*K*m, l)
        t = float(row['t_myr'])-float(row['bright_myr'])
        for k in ['d_min','d_flat','d_max']:
            mode = 'constant' if k == 'd_flat' else 'variable'
            close(float(row[k])*t, required_time(pre,0.,mode,k == 'd_max')[0])
        assert float(row['d_min']) < 1 < float(row['d_flat']) < float(row['d_max'])
        if pt == 'mid':
            main[key] = row
    assert not expected
    upper = next(r for r in rows if r['case'] == 'K1007' and r['point'] == 'high')
    assert float(upper['bright_myr']) < .076 and float(upper['lum']) < 2e47
    # Single transparent episode, extreme box in the note. Exact cgs arithmetic.
    added = Fraction(2*10**47*76000*31557600*943, 198847*10**28*29979245800**2*57)
    assert added < 4440419 and added/(400000000-100) < Fraction('0.01111')
    # Reproduce a sub-Eddington history by evolving both segments followed
    # by a bright interval with constant luminosity and decreasing lambda.
    ref = main['D1120']
    pre = float(ref['pre_mass'])
    switch = pre-FRAC*(pre-100)
    lam = float(ref['d_min'])
    t1 = TE*LO*log(switch/100)/lam
    t2 = float(ref['t_myr'])-float(ref['bright_myr'])-t1
    assert t2 > 0 and max(lam,float(ref['lambda_start'])) < 1
    close(100*exp(lam*t1/(TE*LO))*exp(lam*t2/(TE*HI)), pre)
    return main


def check_duty(main):
    expected = {(k,d,mode) for k in main for d in (.05,.1,.25,.5,.75,1.)
                for mode in ('constant','variable')}
    for r in read('-duty'):
        key, duty, mode = r['case'], float(r['duty']), r['mode']
        expected.remove((key,duty,mode))
        ref = main[key]
        pre = float(ref['pre_mass'])
        t = float(ref['t_myr'])-float(ref['bright_myr'])
        q = float(ref['d_flat' if mode == 'constant' else 'd_min'])
        close(r['excess'], duty*max(0.,q/duty-1))
        x = float(r['super_inf'])
        assert 0 <= x < 1 and (x == 0) == (q <= duty)
        if not x:
            continue
        close(required_time(pre,x,mode)[0],t*duty)
        assert required_time(pre,x*.999,mode)[0] > t*duty
        # At a strictly larger fraction the remaining on-time is positive.
        a,b = required_time(pre,x*1.001,mode)
        assert 0 < t*duty-a < b  # finite super-Eddington ratio b/(t*duty-a)
    assert not expected


def finite_problem():
    # Independently enumerate which of eight equal mass bins are super-
    # Eddington, and which carry high efficiency, including both orderings.
    bins = range(8)
    w = [log((2+i)/(1+i)) for i in bins]
    for high in range(9):
        for early in range(9):
            best = min(sum(w[i]*(HI if i in hot else LO) for i in bins if i not in fast)
                       for fast in combinations(bins,early) for hot in combinations(bins,high))
            close(best, LO*log(9/(1+early)) + (HI-LO)*log(9/(9-max(0,high-early))))


if __name__ == '__main__':
    check_duty(check_data())
    finite_problem()
    print('18 histories, 96 bounds and 81 finite allocation tests passed')
