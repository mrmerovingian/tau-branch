"""Independent optical energy calculation and uniform bounds on E and E4."""
import csv
from fractions import Fraction as F
from math import exp, expm1, fsum, isclose, isfinite
from pathlib import Path

DATA = Path(__file__).resolve().parents[1]/'data'/'kinetic.csv'
ETA = F(1, 4096)
DELTA = F(1, 50)
SCALE = 1 << 80


def exp_bounds(num, den):
    """Enclose SCALE exp(-num/den) by integers using 1-y <= exp(-y) <= 1/(1+y)."""
    assert num >= 0 and den > 0
    if num >= 80*den:
        return 0, 1  # e > 2
    depth = 32
    d = den << depth
    lo = SCALE-(num*SCALE+d-1)//d
    hi = (SCALE*d+d+num-1)//(d+num)
    for _ in range(depth):
        lo = lo*lo//SCALE
        hi = (hi*hi+SCALE-1)//SCALE
    return lo, hi


def lower(x):
    num, den = x.as_integer_ratio()
    return F(exp_bounds(num, den)[0], SCALE)


def elementary():
    # The detector-to-minimum displacement bounds x_e by .046.
    xe = F(1, 25)+(F(exp_bounds(2, 5)[1], SCALE)-lower(F(4, 5)))/40
    assert xe < F(46, 1000)
    k = lower(DELTA/2+ETA/2)/(1+F(46, 1000))
    assert k > F(946, 1000)
    assert F(946, 1000)*(lower(DELTA/2)+40*lower(F(4, 5)*F(9, 70))) > 35


def four_cells(m):
    """Exact lower bounds, uniform in phase. Each ramp uses m Riemann panels."""
    assert m % 2 == 0
    f = [(0, 0)]+[exp_bounds((m-2*i)**2, 4*i*(m-i)) for i in range(1, m)]+[(0, 0)]
    # f is monotone on each panel. S is its normalized cumulative integral.
    low = [min(p[0], q[0]) for p, q in zip(f, f[1:])]
    high = [max(p[1], q[1]) for p, q in zip(f, f[1:])]
    denom_lo, denom_hi = sum(low), sum(high)
    sl = sh = ql = qh = 0
    q = [(0, 0)]
    for a, b in zip(low, high):
        # Integrate monotone S with the left and right sums. The units
        # of ql, qh are SCALE*m, to be used directly in the exponent.
        ql += sl*SCALE//denom_hi
        sl += a
        sh += b
        qh += (sh*SCALE+denom_lo-1)//denom_lo
        q.append((ql, qh))
    assert ql <= SCALE*m//2 <= qh
    q[-1] = (SCALE*m//2, SCALE*m//2)  # Q(1)=1/2 by symmetry

    def h_bounds(i, rate):
        a, b = q[i]
        den = 50*SCALE*m
        return exp_bounds(rate*b, den)[0], exp_bounds(rate*a, den)[1]

    # With h=1/a the first ramp is exp(-delta Q(1-z)), the second
    # exp(-40 delta Q(z)). Integral h dt = conformal length of each cell.
    h = [h_bounds(i, 1) for i in reversed(range(m+1))]
    h.extend(h_bounds(i, 40) for i in range(1, m+1))
    width = m//2
    tau_max = F(0)
    poly_min = F(h[0][0]+40*h[-1][0], SCALE)
    for start in range(0, 2*m, width):
        end = start+width
        high_sum = sum(max(h[i][1], h[i+1][1]) for i in range(start, end))
        dtau = DELTA*high_sum/(m*SCALE)
        tau_max += dtau
        change = max(h[start][0]-h[end][1], h[end][0]-h[start][1], 0)
        poly_min += F(change, SCALE)**2/dtau
    # K(b)=exp(-b eta)/(h_T+r_T(0)). The minimum is at b=+1/2.
    r_max = F(1, 50)+(F(h[-1][1], SCALE)-lower(F(4, 5)))/40+tau_max
    k_min = lower(ETA/2)/(F(h[0][1], SCALE)+r_max)
    # E - 35.7 is the f-weighted mean of K(h1+40*h2)-35.7. Bound
    # the signed integrand before normalization to retain cancellation.
    # On panel i the minimum of h1 is at the left edge, h2 at the right.
    threshold = F(357, 10)
    excess = F(0)
    for i in range(m):
        c = k_min*F(h[i][0]+40*h[m+i+1][0], SCALE)-threshold
        excess += c*(low[i] if c >= 0 else high[i])
    assert excess > 0
    return k_min*poly_min, threshold+excess/denom_hi


def cumulative(f):
    """Numerical Simpson primitive, including interpolated midpoints."""
    out = [0.]
    n = len(f)-1
    for i in range(0, n, 2):
        a, b, c = f[i:i+3]
        out.extend((out[-1]+(5*a+8*b-c)/(12*n), out[-1]+(a+4*b+c)/(3*n)))
    return out


def energies(m):
    f = [0.]+[exp(-(m-2*i)**2/(4*i*(m-i))) for i in range(1, m)]+[0.]
    s = cumulative(f)
    s = [u/s[-1] for u in s]
    q = cumulative(s)
    h1 = [exp(-.02*w) for w in reversed(q)]
    h2 = [exp(-.8*w) for w in q]
    h = h1+h2[1:]
    tau = [.04*x for x in cumulative(h)]
    X0 = .02-exp(-.8)/40
    rT = X0+h[-1]/40+tau[-1]
    k0 = 1/(h[0]+rT)
    ends = h[0]+40*h[-1]
    # Integration by parts on the exact ray. Polynomial energies follow
    # from telescoping Delta(h^2/r); unlike kinetic.py no optical divisions.
    total = ends+.02*cumulative([a*(1-v)**2 for a, v in zip(h1, s)])[-1]
    total += .02*cumulative([a*(40*v)**2 for a, v in zip(h2, s)])[-1]
    by_n = {}
    last = 0.
    for n in (1, 2, 4, 8, 16, 32):
        j = 2*m//n
        poly = ends+fsum((h[i+j]-h[i])**2/(tau[i+j]-tau[i])
                         for i in range(0, 2*m, j))
        assert last < poly < total
        by_n[n] = last = poly
    return k0, X0, total, by_n


def check_rows():
    with DATA.open() as stream:
        table = [{k: float(v) for k, v in p.items()} for p in csv.DictReader(stream)]
    assert len(table) == 41*6
    assert all(isfinite(x) for p in table for x in p.values())
    k0, x0, total, poly = energies(8192)
    assert [(p['b'], p['n']) for p in table] == [(j/40, n) for j in range(-20, 21)
                                                  for n in poly]
    center = {p['n']: p for p in table if p['b'] == 0}
    err = 0.
    for row in table:
        b, n = row['b'], row['n']
        scale = exp(-b/4096)
        k, x = k0*scale, x0+expm1(b/4096)/k0
        assert k > .946 and 0 < x < .009
        for name, expected in (('K', k), ('X', x), ('energy', k*total), ('polygon', k*poly[n])):
            err = max(err, abs(row[name]-expected))
            assert isclose(row[name], expected, rel_tol=5e-12, abs_tol=1e-14), (row, name, expected)
        for key in ('energy', 'polygon'):
            assert abs(row[key]-scale*center[n][key]) < 1e-11
        assert row['polygon'] < row['energy']
        assert (row['polygon'] > 35) == (n >= 4)
    print(f'{len(table)} rows, max absolute difference {err:.3g}, '
          f'E(0)={k0*total:.10f}, E4(0)={k0*poly[4]:.10f}')


if __name__ == '__main__':
    elementary()
    polygon, exact = four_cells(8192)
    assert polygon > F(35022, 1000)
    assert exact > F(35706, 1000) > F(357, 10)
    print('Uniform in b: K > 0.946, E4 > 35.022, E > 35.706')
    check_rows()
