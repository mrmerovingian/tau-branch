"""Exact scales on a smooth annulus and limiting variation with a radial derivative cap."""
import csv
import json
import math
from fractions import Fraction as Q
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def cell(power, width, amplitude):
    r1, r2 = Q(5, 4), Q(7, 4)
    k, d, eta = Q(1, 10**power), Q(1, 2**width), Q(1, 2**amplitude)
    cosm = (1-3*k)/4
    count = math.ceil((r2-r1)/(k*d))
    w = (r2-r1)/count
    mass = ((r2-r1)*(1-k)-cosm*(r2**3-r1**3)/3)/2
    def energy(f):
        return float(eta*mass)/math.sqrt(1+float(eta**2*f))
    lower, upper = k+3*w/r2, k+5*w/r1
    # Bound the integral outside and inside the intervals supporting U.
    return dict(power=power, width=width, amplitude=amplitude, k=float(k), delta=float(d),
                eta=float(eta), cosm=float(cosm), count=count, length=float(w),
                span=float(w*d), mass=float(mass), u=2**amplitude,
                variation=int(count/eta), slope=float(8/(w*d*eta)),
                energyMin=energy(upper), energyMax=energy(lower),
                lossMin=1-math.sqrt(float(k/lower)),
                lossMax=1-(1-float(d))*math.sqrt(float(k/upper)))


def curve(tick):
    g = Q(tick, 12)
    ratio = max(0, 1-Q(4, 3)/g)
    return dict(tick=tick, cap=float(g), ratio=float(ratio),
                limit=float(ratio)*(4-2*math.log(2)), empty=tick<=16)


def main():
    cells = [cell(p, w, a) for p in range(2, 7) for w in [4, 6, 8] for a in [2, 4, 6]]
    caps = [curve(j) for j in range(12, 121)]
    for rows, name in [(cells, 'oscillations'), (caps, 'radial-cap')]:
        with (ROOT/'data'/f'{name}.csv').open('w', encoding='utf8', newline='') as f:
            writer = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator='\n')
            writer.writeheader()
            writer.writerows(rows)
    data = json.dumps(dict(cells=cells, caps=caps), separators=(',', ':'), allow_nan=False)
    (ROOT/'assets/oscillations-data.js').write_text('window.oscillationsData='+data+';\n')
    print(len(cells), 'smooth families and',len(caps),'cap values')


if __name__ == '__main__':
    main()
