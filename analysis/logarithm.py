"""Two explicit asymptotic terms. No finite-n optimisation or spacetime integration."""
from pathlib import Path
import csv
import math
import json

ROOT = Path(__file__).resolve().parents[1]
MODES = ('critical', 'balance', 'power')


def constants(N, rho, E):
    area = 2*(N+rho-2*rho**2+2*rho*math.log(rho))
    left = rho**-2 + (math.log(rho)-.5)/rho - 1 + 1.5*rho
    right = (N-1)/rho**2 + 1-1/N
    width = 4*E*N**2/area
    return area, left, right, width, width*(left+right)


def root(eps):
    # y=(N-B)/B. Iterating for y avoids subtracting two nearly equal radii.
    y = math.sqrt(eps/3)
    for _ in range(6):
        y = math.sqrt(eps/(3+2*y))
    return y


def terms(power, mode, N=2., rho=.5, E=.25):
    k = 10.**(-power)
    log = -math.log(k)
    eps = {'critical': 3*k, 'balance': k*log**2, 'power': math.sqrt(k)}[mode]
    assert 1 > eps > k*(3-3*k+k**2) or mode == 'critical' and 1 > eps == 3*k
    y = root(eps)
    c0 = 2*y
    area, left, right, width, coefficient = constants(N, rho, E)
    radius_term = 2*N*y/(1+y)
    transfer_term = coefficient * math.sqrt(k) * -math.log(c0)
    scale = math.sqrt(eps) if mode == 'power' else math.sqrt(k)*log
    return dict(mode=mode, power=power, kappa=k, epsilon=eps, N=N, rho=rho, E=E,
                c0=c0, A_N=area, D_left=left, D_right=right, width_factor=width,
                C_star=coefficient, geometric=radius_term, transport=transfer_term,
                scale=scale, geometric_scaled=radius_term/scale, transport_scaled=transfer_term/scale)


def rows():
    return [terms(p,m) for m in MODES for p in range(6, 97)]


def build():
    data = rows()
    with (ROOT/'data/logarithm.csv').open('w', encoding='utf8', newline='') as stream:
        writer = csv.DictWriter(stream, data[0], lineterminator='\n')
        writer.writeheader()
        writer.writerows(data)
    dataset = {m:[[d['geometric_scaled'],d['transport_scaled'],d['scale']]
                  for d in data if d['mode']==m] for m in MODES}
    dataset.update(C=data[0]['C_star'],left=data[0]['D_left'],right=data[0]['D_right'],
                   width=data[0]['width_factor'])
    (ROOT/'assets/logarithm-data.js').write_text(
        'window.logTerms='+json.dumps(dataset,separators=(',',':'))+';\n',encoding='utf8')
    print(len(data), 'cases. Coefficient in the critical limit', dataset['C']/2)


if __name__ == '__main__':
    build()
