"""Conditional two-phase histories. See notes/growth-history.md for units and data."""
import csv
from math import log, log1p
from pathlib import Path

if __package__:
    from .dawn import EDD, MYR, TE, age
else:
    from dawn import EDD, MYR, TE, age


DATA = Path(__file__).resolve().parents[1] / 'data'
SEED, Z0 = 100., 20.
ION = 8.63e-11   # Davies et al., erg per ionizing photon
R0, R1, RG = .057/.943, .20/.80, .10/.90
PHI = (RG - R0) / (R1 - R0)


def required(m, t, x=0., variable=True):
    """Infimum of time below or at Eddington, in units of the hidden interval.

    Free allocation of a mass fraction x above Eddington. Put that fraction
    first, give it as much high-efficiency mass as possible, and put the rest
    of the high-efficiency mass last. Time on the first segment tends to zero.
    """
    assert SEED < m and t > 0 and 0 <= x <= 1
    dm = m - SEED
    base = log(m/(SEED + x*dm))
    if not variable:
        return TE/t * RG * base
    end = -log1p(-max(PHI-x, 0.)*dm/m)
    return TE/t * (R0*base + (R1-R0)*end)


def super_infimum(m, t, duty, variable):
    """Sharp infimum on the super-Eddington mass fraction without a peak cap."""
    assert 0 < duty <= 1
    if required(m, t, 0., variable) <= duty:
        return 0.
    lo, hi = 0., 1.
    for _ in range(85):
        mid = (lo + hi)/2
        if required(m, t, mid, variable) > duty:
            lo = mid
        else:
            hi = mid
    return (lo + hi)/2


def scenarios(source):
    for row in source:
        z = float(row['z'])
        mass = float(row['mass']) if row['mass'] else 10**float(row['logM'])
        rate = float(row['Q']) if row['Q'] else 10**float(row['logQ'])
        if row['lum']:
            lum = float(row['lum'])
        elif row['logL']:
            lum = 10**float(row['logL'])
        else:
            lum = ION * rate
        if row['N']:
            times = [('mid', float(row['N'])/rate/MYR)]
        else:
            central = float(row['logt'])
            times = [(label, 10**(central+offset-6)) for label, offset in
                     [('mid', 0.), ('low', -float(row['minus'])), ('high', float(row['plus']))]]
        for point, bright in times:
            t = age(z) - age(Z0)
            photons = rate * bright * MYR
            energy = lum * bright / (EDD*TE)  # energy radiated in solar mass units
            pre = mass - energy/RG
            hidden = t - bright
            assert 0 < bright < t and SEED < pre < mass
            slow = R0*log(pre/SEED) + (R1-R0)*log1p(PHI*(pre-SEED)/SEED)
            yield dict(case=row['case'], point=point, name=row['name'], z=z,
                       mass=mass, lum=lum, t_myr=t, bright_myr=bright, photons=photons,
                       c_ion=lum/rate, f10=energy/(RG*(mass-SEED)),
                       eps_clear=energy/(mass-SEED+energy),
                       seed_floor=max(0., mass-energy/R0), pre_mass=pre,
                       lambda_start=lum/(EDD*pre), lambda_now=lum/(EDD*mass),
                       d_min=required(pre, hidden), d_flat=required(pre, hidden, 0., False),
                       d_max=TE*slow/hidden)


def bounds(rows):
    for row in rows:
        if row['point'] != 'mid':
            continue
        m, t = row['pre_mass'], row['t_myr'] - row['bright_myr']
        for duty in (.05, .1, .25, .5, .75, 1.):
            for variable in (True, False):
                d = required(m, t, 0., variable)
                yield dict(case=row['case'], duty=duty,
                           mode='variable' if variable else 'constant',
                           excess=max(0., d-duty),
                           super_inf=super_infimum(m, t, duty, variable))


def save(filename, rows):
    with (DATA/filename).open('w', newline='', encoding='utf-8') as f:
        out = csv.DictWriter(f, fieldnames=rows[0], lineterminator='\n')
        out.writeheader()
        out.writerows(rows)


if __name__ == '__main__':
    with (DATA/'growth-history-source.csv').open(encoding='utf-8') as source:
        histories = list(scenarios(csv.DictReader(source)))
    limits = list(bounds(histories))
    save('growth-history.csv', histories)
    save('growth-history-duty.csv', limits)
    print(len(histories), 'histories,', len(limits), 'duty constraints')
