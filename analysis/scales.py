"""Comparison profiles from (3), (20) and (21). Does not solve a spacetime."""
import csv
import json
import math
from pathlib import Path

from logarithm import root  # y=(N-B)/B solves epsilon=y^2(3+2y)

ROOT = Path(__file__).resolve().parents[1]
N, RHO, ENERGY, WIDTH = 2., .5, .25, .1


def row(power, percent):
    n = 10.**power
    xi = percent/100
    eps = 3/(n*n)
    y = root(eps)
    B = N/(1+y)
    lam = (1-eps)/(N*N)
    c0 = 2*y
    L = -math.log(c0)
    c_left = c0 + WIDTH*lam*(2*B-WIDTH)
    length = math.log(c_left/c0)
    cx = math.exp(-xi*L)
    assert c0 < cx < c_left
    rx = math.sqrt((1-cx)/lam)
    width = (cx-c0)/(lam*(B+rx))
    area = 2*(B+RHO-2*RHO**2+2*RHO*math.log(RHO))
    K = math.sqrt(4*ENERGY/area)
    q = K*K*(1-xi)*L/(n*lam)
    amp = math.sqrt(n)*K*width
    factor = N*math.sqrt(ENERGY/(area+2*B*y))*2**xi
    lead = factor*10**(power*(.5-xi))
    return dict(power=power, xi=xi, c0=c0, L=L, radial_width=width,
                Q_reference=q, Q_share=(1-xi)*L/length, Q_limit=1-xi,
                F_reference=amp, F_share=width/WIDTH, F_leading=lead,
                F_coefficient=factor, slope=.5-xi)


def build():
    data = [row(p,i) for p in range(6,49) for i in range(20,81)]
    with (ROOT/'data/scales.csv').open('w', encoding='utf8', newline='') as stream:
        writer = csv.DictWriter(stream, data[0], lineterminator='\n')
        writer.writeheader()
        writer.writerows(data)
    fields = ('Q_share', 'F_share', 'F_reference')
    # 43 rows of 61 equally spaced cutoffs, packed to load from disk without fetch.
    points = [[[d[f] for f in fields] for d in data if d['power']==p] for p in range(6,49)]
    (ROOT/'assets/scales-data.js').write_text(
        'window.scaleProfiles='+json.dumps(points,separators=(',',':'))+';\n',encoding='utf8')
    print(len(data),'pairs. Limit at xi=1/2:',row(48,50)['F_coefficient'])


if __name__ == '__main__':
    build()
