"""V404 Cyg, conditional flux limits and a separate synthetic recovery test."""
import csv
import math
from pathlib import Path
from random import Random
from statistics import NormalDist

DATA = Path(__file__).resolve().parents[1] / 'data'
H, C, K = 6.62607015e-34, 299792458, 1.380649e-23
SIGMA = 2 * math.pi**5 * K**4 / (15 * H**3 * C**2)
KPC = 648000000 * 149597870700 / math.pi
LSUN, DIST = 3.828e26, 2.226
# Borowski et al. (2025), Table 1. Post-TSO, 2023-10-15 UTC.
# Filter, pivot and bandwidth (um), start, extinction-corrected Fnu and error (mJy).
MIRI = (
    ('F1280W', 12.810, 2.47, '00:33:15.659', .696, .010),
    ('F1500W', 15.064, 2.92, '00:40:35.082', .584, .010),
    ('F1800W', 17.984, 2.95, '00:47:51.155', .402, .010),
    ('F2100W', 20.795, 4.58, '00:55:05.476', .377, .010),
    ('F2550W', 25.365, 3.67, '01:03:07.724', .362, .010),
)
WAVE = tuple(row[1] for row in MIRI)
REF = WAVE[3]
Z = NormalDist().inv_cdf(1 - .05 / len(MIRI))


def flux(wave, temperature=300, distance=DIST):
    """mJy per nominal solar luminosity. Wavelength in um, distance in kpc."""
    nu = C * 1e6 / wave
    b = 2 * H * nu**3 / C**2 / math.expm1(H * nu / (K * temperature))
    return 1e29 * LSUN * b / (4 * (distance * KPC)**2 * SIGMA * temperature**4)


SIGNAL = tuple(flux(w) for w in WAVE)
STAR = tuple(flux(w, 4500) / flux(REF, 4500) for w in WAVE)
DISK = tuple((REF / w)**(1/3) for w in WAVE)


def photometry():
    for (name, wave, width, time, y, err), unit, star, disk in zip(MIRI, SIGNAL, STAR, DISK):
        # A sensitivity check with a uniform average in wavelength, not MIRI throughput.
        box = sum(flux(wave + width * ((j+.5)/256 - .5)) for j in range(256)) / 256
        cap = y + Z * err
        yield dict(band=name, utc='2023-10-15T'+time+'Z', pivot_um=wave, width_um=width,
                   dered_mJy=y, stat_mJy=err, model_1kpc_mJy=flux(wave, distance=1),
                   model_10kpc_mJy=flux(wave, distance=10), model_2p226kpc_mJy=unit,
                   limit_Lsun=cap/unit, box_limit_Lsun=cap/box,
                   cal5_limit_Lsun=(y + Z * math.hypot(err, .05*y))/unit,
                   star_cap21_mJy=cap/star, disk_cap21_mJy=cap/disk,
                   jet_cap21_mJy=cap, dust300_cap21_mJy=cap*SIGNAL[3]/unit)


def mock(rng, injected=0., dust300=0.):
    """Illustrative priors only. Amplitudes at REF in mJy or bolometric in Lsun."""
    u = rng.uniform
    star, disk, jet = u(.06, .24), u(0, .08), u(.03, .30)
    alpha = u(-.3, .3)
    dust, temp = (u(0, .02) if rng.random() < .5 else 0.), u(180, 550)
    return tuple(star*s + disk*d + jet*(REF/w)**alpha*u(.8, 1.2)
                 + dust*flux(w, temp) + dust300*flux(w, 300) + injected*unit
                 + rng.gauss(0, .01)
                 for w, s, d, unit in zip(WAVE, STAR, DISK, SIGNAL))


def score(measured):
    """Brightness screen. This cannot determine the origin of the radiation."""
    return min(y / unit for y, unit in zip(measured, SIGNAL))


def wilson(hits, n):
    z = NormalDist().inv_cdf(.975)
    p = hits/n
    a = p + z*z/(2*n)
    b = z * math.sqrt((p*(1-p) + z*z/(4*n))/n)
    scale = 1 + z*z/n
    return max(0., (a-b)/scale), min(1., (a+b)/scale)


def zero_limit(n, completeness, false_alarm=0.):
    """Illustrative fixed efficiencies, identical independent systems, zero flags."""
    p = 1 - .05**(1/n)
    if not (0 <= false_alarm < completeness <= 1) or false_alarm > p:
        raise ValueError('No informative zero-count inversion under this model')
    return min(1., (p-false_alarm)/(completeness-false_alarm))


def recovery():
    training, test, order = Random(310), Random(311), Random(312)
    cut = sorted(score(mock(training)) for _ in range(9999))[9899]
    n = 10000
    groups = [(lum, 0.) for lum in (0., .005, .01, .02, .03, 1.)] + [(0., 1.)]
    truth = groups * n
    order.shuffle(truth)
    spectra = (mock(test, *label) for label in truth)
    flags = [score(y) > cut for y in spectra]
    for lum, dust in groups:
        hits = sum(flag for flag, label in zip(flags, truth) if label == (lum, dust))
        lo, hi = wilson(hits, n)
        yield dict(injected_Lsun=lum, extra_dust300_Lsun=dust, cut_Lsun=cut, n=n,
                   hits=hits, flag_rate=hits/n, wilson95_lo=lo, wilson95_hi=hi)


def save(name, rows):
    with (DATA / name).open('w', newline='', encoding='utf-8') as f:
        writer = csv.DictWriter(f, rows[0], lineterminator='\n')
        writer.writeheader()
        for row in rows:
            writer.writerow({k: format(v, '.11g') if isinstance(v, float) else v
                             for k, v in row.items()})


if __name__ == '__main__':
    real, sim = list(photometry()), list(recovery())
    save('thermal.csv', real)
    save('thermal-injections.csv', sim)
    print('V404 Cyg, L95/Lsun', min(r['limit_Lsun'] for r in real))
    print('Hypothetical N=60, 0 flags, f95', zero_limit(60, sim[-2]['flag_rate'],
                                                       sim[0]['flag_rate']))
