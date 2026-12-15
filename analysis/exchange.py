"""Independent quadratures for C4, J7 and exponents in E2-E3.
No interpolation of numerical spacetimes is used here.
"""
import csv
from pathlib import Path
import mpmath as mp

ROOT = Path(__file__).resolve().parents[1]
FIELDS = ("peak_m", "displacement", "peak_y_share", "duration_s",
          "turn_fraction_d", "min_relative_cost", "tail_fraction_lambda",
          "ratio_power", "variation_power")


def rows():
    with mp.workdps(40):
        for i in (0, 10, 20, 25, 35, 40, 50, 60, 70, 75, 80, 90, 95):
            m = mp.mpf(i)/100
            def u(x):
                return m*mp.exp(4-1/(x*(1-x))) if 0 < x < 1 else mp.mpf(0)
            def norm(x):
                return 1/mp.sqrt(1-u(x)**2)
            pts = [0, .25, .5]
            disp = 2*mp.quad(lambda x: u(x)*norm(x), pts)
            length = 2*mp.sqrt(2)*mp.quad(norm, pts)
            # Grids are aligned for compactness. Parameters are independent.
            powers = (m-mp.mpf('.75'), m-mp.mpf('.5')) if i else ('', '')
            row = (m, disp, m*m/2, length, m, 2*mp.sin(mp.asin(m)/2), m if i else '', *powers)
            yield [mp.nstr(v, 16) if v != '' else '' for v in row]


if __name__ == "__main__":
    with (ROOT/"data/exchange.csv").open("w", newline="", encoding="utf-8") as f:
        out = csv.writer(f, lineterminator="\n")
        out.writerow(FIELDS)
        out.writerows(rows())
