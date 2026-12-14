"""Независимая проверка сборки, статического давления и пылевого коллапса."""
import csv
from functools import lru_cache
from itertools import product
import json
from math import fsum, isclose, pi, sqrt
from pathlib import Path
import subprocess


ROOT = Path(__file__).resolve().parents[1]
C, G, GM_SUN, AU = 299792458, 6.67430e-11, 1.3271244e20, 149597870700
M_SUN, YEAR, SEED = GM_SUN/G, 365.25*86400, 1e6
MP, THOMSON, SIGMA = 1.67262192369e-27, 6.6524587321e-29, 5.670374419e-8
KEYS = ('R_AU', 'w', 'lambda', 'eta')


def close(a, b, tol=2e-11, atol=0.):
    assert isclose(a, b, rel_tol=tol, abs_tol=atol), (a, b)


def integral(fn, upper=1., parts=4):
    """Составная квадратура Гаусса с восемью узлами на отрезок."""
    weights = ((.1834346424956498, .3626837833783620),
               (.5255324099163290, .3137066458778873),
               (.7966664774136267, .2223810344533745),
               (.9602898564975363, .1012285362903763))
    h = upper/(2*parts)
    return h*fsum(w*(fn(h*(2*i+1-z))+fn(h*(2*i+1+z)))
                  for i in range(parts) for z, w in weights)


def inverse(fn, target, hi):
    lo = 0.
    assert fn(lo) <= target <= fn(hi)
    for _ in range(52):
        mid = (lo+hi)/2
        if fn(mid) < target:
            lo = mid
        else:
            hi = mid
    return (lo+hi)/2


@lru_cache(None)
def center_pressure(compactness):
    """Интегрируем ТОВ к центру от p(R)=0. x=r/R, y=p/(ρc²)."""
    def slope(x, y):
        return -compactness*x*(1+y)*(1+3*y)/(2*(1-compactness*x*x))
    n = 256
    h, y = -1/n, 0.
    for j in range(n):
        x = 1+j*h
        a = h*slope(x, y)
        b = h*slope(x+h/2, y+a/2)
        c = h*slope(x+h/2, y+b/2)
        d = h*slope(x+h, y+c)
        y += (a+2*b+2*c+d)/6
    return y


@lru_cache(None)
def threshold(w):
    return inverse(center_pressure, w, .30)


def luminosity(mass, fraction):
    # Из баланса сил на протоне и электроне. Масса выражена в M☉.
    return fraction*(GM_SUN*mass*MP)*(4*pi*C/THOMSON)


def budget(mass, fraction, efficiency):
    """Интегрируем dt/dM без логарифма и проверяем баланс двух потоков."""
    def values(x):
        m = SEED+(mass-SEED)*x**4
        dm = 4*(mass-SEED)*x**3
        rad = luminosity(m, fraction)/(M_SUN*C*C)
        inflow = rad/efficiency
        dt = dm/(inflow-rad)
        return dt/YEAR, dt*inflow, dt*rad
    return tuple(integral(lambda x: values(x)[j], parts=32) for j in range(3))


def optical(u):
    return integral(lambda z: 2/(1+z*z), u)


def remaining(u):
    # a=R(t)/R, u=√(a/(1−a)). Из сохранения энергии пыли
    # (da/ds)^2=1/a−1 при s=τc√C/R. Для света dη=ds/a.
    return integral(lambda z: 2*z*z/(1+z*z)**2, u)


def distance(compactness, fraction=1.):
    # Радиальная конформная длина от центра до метки r_i/R=fraction.
    return integral(lambda x: sqrt(compactness/(1-compactness*x*x)), fraction)


@lru_cache(None)
def clocks(compactness):
    # Вторая половина интеграла до u=∞ вычисляется заменой z→1/z.
    full = remaining(1.)+integral(lambda z: 2/(1+z*z)**2)
    chi = distance(compactness)
    horizon = sqrt(compactness/(1-compactness))
    center = inverse(optical, optical(horizon)+chi, 1.5)
    signal = inverse(optical, chi, 1.)
    rem = remaining(horizon)
    return dict(center_s=full-remaining(center), surface_s=full-rem, end_s=full,
                remaining_s=rem, signal_s=full-remaining(signal))


def growth(row, state):
    mass = state['mass']
    radius = row['R_AU']*AU
    k = 2*GM_SUN*mass/(radius*C*C)
    close(state['compactness'], k)
    close(state['pressure'], center_pressure(k), 4e-10)
    time, inflow, loss = budget(mass, row['lambda'], row['eta'])
    close(state['years'], time)
    close(state['accumulated'], inflow)
    close(state['loss'], loss)
    power = 4*pi*radius**2*SIGMA*state['temperature']**4
    close(power*(1-k), luminosity(mass, row['lambda']))


def collapse(row, state):
    a, k, radius = state['x'], row['C'], row['R_AU']
    scale = radius*AU/(C*sqrt(k))
    assert 0 <= a <= 1
    close(state['radius'], radius*a)
    if a == 0:
        assert state['criticality'] is None and state['density'] is None  # JSON от Infinity
    else:
        close(state['criticality']*a, k)
        close(state['density']*a**3, row['rho_kg_m3'])
    # Две регулярные квадратуры вместо разности близких чисел у концов.
    if a <= .5:
        z = sqrt(a/(1-a))
        left_eta = optical(z)
        left_time = scale*remaining(z)
    else:
        z = sqrt((1-a)/a)
        left_eta = 2*optical(1.)-optical(z)
        left_time = row['end_s']-scale*integral(lambda x: 2/(1+x*x)**2, z)
    close(state['u']+left_eta, pi)
    close(state['left'], left_time, atol=2e-8)
    close(state['seconds']+left_time, row['end_s'])
    chi = distance(k)
    # Метка света от центра до поверхности увеличивается с η с единичной скоростью.
    if left_eta >= 3*chi-1e-12:
        close(state['horizon'], 0, atol=1e-9)
    elif left_eta <= 2*chi+1e-12:
        close(state['horizon'], row['Rs_AU'])
    else:
        label = state['horizon']/state['radius']
        assert 0 < label < 1
        close(distance(k, label), 3*chi-left_eta)


def browser_cases(inputs):
    js = """
    const {model,growing,collapse}=require('./assets/assembly-model.js');
    const rows=JSON.parse(require('node:fs').readFileSync(0,'utf8'));
    const output=rows.map(args=>{
      const m=model(...args), b=Math.asin(Math.sqrt(m.C));
      const gs=[0,.125,.5,.9,1].map(t=>[t,growing(m,t)]);
      const angles=[0,Math.PI/3,...[3,2.75,2.5,2.25,2,1,0].map(j=>Math.PI-j*b)];
      const cs=angles.map(u=>collapse(m,u));
      const end=cs[cs.length-1];
      if(end.density!==Infinity || end.criticality!==Infinity) throw Error('singular end');
      return [m,gs,cs];
    });
    process.stdout.write(JSON.stringify([model(),output]));
    """
    res = subprocess.run(['node', '-e', js], input=json.dumps(inputs), cwd=ROOT,
                         text=True, capture_output=True, check=True)
    return json.loads(res.stdout)


def check():
    with (ROOT/'data'/'assembly.csv').open() as src:
        rows = [{name: float(value) for name, value in row.items()} for row in csv.DictReader(src)]
    inputs = [tuple(row[k] for k in KEYS) for row in rows]
    grid = set(product((50,100,500), (.005,.016,.05,.1), (.01,.3,1), (.01,.1,.3)))
    assert len(rows) == len(grid) and set(inputs) == grid
    defaults, frontend = browser_cases(inputs)
    assert len(rows) == len(frontend) and defaults == rows[0]
    errors = []
    for row, (m, gs, cs) in zip(rows, frontend):
        assert row == m
        k = threshold(row['w'])
        radius = row['R_AU']*AU
        close(k, row['C'])
        mass = radius*k*C*C/(2*GM_SUN)
        assert mass > SEED
        close(mass, row['M_solar'])
        close(row['Rs_AU']*AU, k*radius)
        close(4*pi*radius**3*row['rho_kg_m3']/3, mass*M_SUN)
        close(luminosity(mass, row['lambda']), row['luminosity_W'])
        close(row['inflow_solar']-row['radiated_solar'], mass-SEED)
        close(gs[0][1]['mass'], SEED)
        close(gs[-1][1]['mass'], mass)
        for t, state in gs:
            close(state['years'], row['growth_years']*t)
            growth(row, state)
        for key, field in [('accumulated','inflow_solar'),('loss','radiated_solar'),
                           ('temperature','T_K'), ('pressure','w')]:
            close(gs[-1][1][key], row[field])
        for field, s in clocks(k).items():
            estimate = s*radius/(C*sqrt(k))
            close(estimate, row[field])
            errors.append(abs(estimate-row[field])/row[field])
        assert 0 < row['center_s'] < row['surface_s'] < row['signal_s'] < row['end_s']
        close(row['surface_s']+row['remaining_s'], row['end_s'])
        for state in cs:
            collapse(row, state)
    print(f'Проверено {len(rows)} сценариев. Наибольшая относительная ошибка времён {max(errors):.3g}.')


if __name__ == '__main__':
    check()
