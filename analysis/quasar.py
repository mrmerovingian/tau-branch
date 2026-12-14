"""Расчёт в СИ. Светимость и масса задают условный масштаб 3C 273."""
import csv
from math import comb, exp, expm1, fsum, log, log1p, pi, sqrt
from pathlib import Path


C = 299792458
H = 6.62607015e-34
KB = 1.380649e-23
SIGMA = 2*pi**5*KB**4/(15*C**2*H**3)
PC = 149597870700*648000/pi
YEAR = 365.25*86400
RS = 2*3e8*1.3271244e20/C**2
L = 1e40


def radial(name, r):
    """Два опорных узла R, 2R. Мощность и температура относятся к внутреннему."""
    if r <= RS:
        raise ValueError('Оба статических узла должны быть вне горизонта')
    f = 1-RS/r
    dt = 2*(r+RS*log1p(1/f))/C
    flux = L/(4*pi*r*r*f)
    temperature = (flux/(4*SIGMA))**.25
    work = .01*flux  # 1 % от мощности на один квадратный метр
    return dict(case=name, inner_pc=r/PC, dt_s=dt, dt_years=dt/YEAR,
                inner_proper_s=dt*sqrt(f), flux_W_m2=flux, equilibrium_K=temperature,
                work_W=work, reset_bound_per_s=work/(KB*temperature*log(2)))


def profiles():
    thermal_limit = RS/2+sqrt((RS/2)**2+L/(16*pi*SIGMA*300**4))
    cases = [('10_rs', 10*RS), ('150_light_days', 150*86400*C),
             ('1_pc', PC), ('10_pc', 10*PC), ('300_K', thermal_limit),
             ('30_pc', 30*PC), ('100_pc', 100*PC)]
    return [radial(name, r) for name, r in cases]


def local_link():
    """Импульс в одном из двух окон. При равных ответах — случайный выбор."""
    slot, wavelength, power, fraction = 1e-6, 1550e-9, 1e-9, .01
    duration = 2*1.5*1000/C+4*slot
    photons = fraction*power*slot*wavelength/(H*C)
    background = 1e-6
    p_error = .5*(exp(-photons-background)-expm1(-background))
    return duration, photons, p_error


def beacon():
    """Источник с интегральным потоком 1 Jy Hz. Условный тест 128 символов."""
    eirp = 4*pi*(757e6*PC)**2*1e-26
    p0 = sum(comb(128, j) for j in range(11))/2**128
    power = fsum(comb(128, j)*.05**j*.95**(128-j) for j in range(11))
    return eirp, p0, power


if __name__ == '__main__':
    rows = profiles()
    target = Path(__file__).resolve().parents[1]/'data'/'quasar.csv'
    with target.open('w', newline='', encoding='utf-8') as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0].keys(), lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)
    print('Локальная связь (с, фотоны, вероятность ошибки)', *local_link())
    print('Маяк (Вт, ложное совпадение на шаблон, мощность теста)', *beacon())
