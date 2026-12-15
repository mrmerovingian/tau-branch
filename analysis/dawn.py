"""Growth envelopes, not virial mass measurements. See notes/dawn.md."""
from math import asinh, exp, log, log10, pi, sqrt
from pathlib import Path
import csv

ROOT = Path(__file__).resolve().parents[1] / 'data'
MPC = 3.085677581491367e22  # m
MYR = 31557600 * 1e6       # s
H0 = 67400 * MYR / MPC     # inverse Myr
OM = .315
EDD = 1.26e38               # erg/s per solar mass
TE = 1.98847e30 * 299792458**2 / (EDD * 1e-7 * MYR)
EFFICIENCIES = (.057, .10, .20)
SEEDS = (100, 100000)


def age(z):
    """Flat matter + cosmological constant, without radiation."""
    return 2*asinh(sqrt((1-OM)/OM)/(1+z)**1.5)/(3*H0*sqrt(1-OM))


def bolometric(m):
    """AB magnitude to log10(Lbol / (erg/s)), Runnoe et al. erratum."""
    nu = 299792458 / 145e-9
    uv = log10(4*pi*(MPC*1e-3)**2*nu) - .4*(m+48.6)  # 10 pc in cm
    return 4.745 + .910*uv + log10(.75)


def duration(z, eps, zstart=20):
    return (age(z)-age(zstart))*(1-eps)/(TE*eps)


def required_cap(edd_mass, seed, n):
    """Smallest common cap c, satisfying Mseed*c*exp(c*n) >= L/EDD."""
    a,b = 0.,1.
    def reaches(c):
        return log(c*seed/edd_mass) + c*n >= 0
    while not reaches(b):
        b *= 2
    for _ in range(64):
        mid = (a+b)/2
        if reaches(mid):
            b = mid
        else:
            a = mid
    return b


def catalog(source):
    for obj in source:
        z = float(obj['z'])
        m = float(obj['M1450'])
        lum = bolometric(m)
        mass = 10**lum/EDD
        for eps in EFFICIENCIES:
            n = duration(z, eps)
            for seed in SEEDS:
                yield dict(name=obj['name'], z=z, M1450=m, eps=eps, seed=seed,
                           logL=lum, delta=lum-float(obj['logL_printed']), t=age(z),
                           dt=age(z)-age(20), e_folds=n, mass_min=mass,
                           seed_min=mass*exp(-n), cap=required_cap(mass,seed,n),
                           soft_cap=required_cap(mass*10**(-.3),seed,duration(z-.1,eps)))


def lines(source):
    for obj in source:
        z,err = float(obj['z']),float(obj['z_error'])
        m,sig = float(obj['logM']),float(obj['logM_error'])
        lam = 10**(float(obj['logL'])-m)/EDD
        for eps in EFFICIENCIES:
            for seed in SEEDS:
                for zstart in (15,20,30):
                    n = duration(z,eps,zstart)
                    yield dict(line=obj['line'],cal=obj['calibration'],eps=eps,seed=seed,
                               start=zstart,t=age(z),dt=age(z)-age(zstart),logM=m,
                               now=lam,mean=log(10**m/seed)/n,seed_min=10**m*exp(-n),
                               low=log(10**(m-sig)/seed)/duration(z-err,eps,zstart),
                               high=log(10**(m+sig)/seed)/duration(z+err,eps,zstart),
                               critical_efficiency=1/(1+TE*log(10**m/seed)/(age(z)-age(zstart))))


def run(name, fn, dest):
    with (ROOT/(name+'.csv')).open() as f:
        rows = list(fn(csv.DictReader(f)))
    with (ROOT/(dest+'.csv')).open('w',newline='') as f:
        out = csv.DictWriter(f,fieldnames=rows[0],lineterminator='\n')
        out.writeheader()
        out.writerows(rows)
    return rows


if __name__ == '__main__':
    sample = run('dawn-source',catalog,'dawn')
    target = run('dawn-lines',lines,'dawn-growth')
    print('t_E',TE,'t20',age(20),'max residual',max(abs(d['delta']) for d in sample))
    for eps in EFFICIENCIES:
        for seed in SEEDS:
            grp = [d for d in sample if d['eps']==eps and d['seed']==seed]
            print(eps,seed,*(sum(d[k]>1 for d in grp) for k in ('cap','soft_cap')),
                  *(f(grp) for f in [lambda x:min(d['seed_min'] for d in x),
                                      lambda x:max(d['seed_min'] for d in x)]))
    print(sample[2])
    print(target[7])
    print([(x['cal'],x['now'],x['mean']) for x in target[7::18]])
