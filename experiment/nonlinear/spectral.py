"""Independent nonlinear characteristic check for the two n=6 ray profiles.

Requires Python 3.10+, NumPy. Usage:
  python3 spectral.py path/to/certificates.csv > spectral.csv
All output rows are floating-point evaluations, not enclosures.
"""
import csv
import math
import sys
from pathlib import Path
import numpy as np
from numpy.polynomial import chebyshev as ch

VMAX = 1/32
OUTPUTS = ('r', 'phi', 'h', 'ru', 'K', 'phiu')
ORDERS = (6, 10, 14, 18)


def operators(n):
    """Chebyshev-Lobatto nodes on [0,1], integration and differentiation."""
    t = -np.cos(np.pi*np.arange(n+1)/n)
    inv = np.linalg.inv(ch.chebvander(t, n))
    Q = ch.chebvander(t, n+1) @ ch.chebint(inv, lbnd=-1, scl=0.5)
    Q[0] = 0
    D = ch.chebvander(t, n-1) @ ch.chebder(inv, scl=2)
    return (t+1)/2, Q, D


def du(A, m):
    return np.einsum('ij,jvk->ivk', A, m)


def dv(A, m):
    return np.einsum('ij,ujk->uik', A, m)


def pack(r, phi, dr, dphi):
    """Data and tangential derivative for R=r², h=log c, psi=r phi."""
    zero = np.zeros_like(r)
    return (np.stack((r*r, zero, r*phi), axis=-1),
            np.stack((2*r*dr, zero, dr*phi+r*dphi), axis=-1))


def static(u, v, sign):
    angle = math.pi/4 + (v-u)/2
    return pack(np.sqrt(2)*np.sin(angle), (u+v)/np.sqrt(2),
                sign*np.cos(angle)/np.sqrt(2), 1/np.sqrt(2))


def extract(Y, U, V):
    R, h, psi = Y.transpose(2, 0, 1)
    if np.min(R) <= 0 or not all(np.isfinite(z).all() for z in (Y, U, V)):
        raise ArithmeticError('Nonpositive radius or nonfinite iterate')
    r = np.sqrt(R)
    phi = psi/r
    ru, rv = U[..., 0]/(2*r), V[..., 0]/(2*r)
    phiu = (U[..., 2]-phi*ru)/r
    phiv = (V[..., 2]-phi*rv)/r
    return r, phi, h, ru, rv, phiu, phiv


def rhs(Y, U, V):
    r, phi, h, ru, rv, phiu, phiv = extract(Y, U, V)
    c = np.exp(h)
    R = Y[..., 0]
    Ruv = c*(R-1)
    huv = (c+2*ru*rv)/R-phiu*phiv
    # The scalar wave equation implies (r phi)_uv = r_uv phi.
    psiuv = (Ruv/2-ru*rv)*phi/r
    return np.stack((Ruv, huv, psiuv), axis=-1)


def peak(z):
    return float(np.max(np.abs(z)))


def solve_panel(bottom, side, width, Q, D):
    x, xu = bottom
    y, yv = side
    seam = peak(x[0]-y[0])
    base = x[:, None, :] + (y-y[0])[None, :, :]
    raw = np.zeros_like(base)
    qu, qv = width*Q, VMAX*Q
    for step in range(1, 61):
        inc = du(qu, raw)
        cross = dv(qv, inc)
        Y = base + cross
        U = xu[:, None, :] + dv(qv, raw)
        V = yv[None, :, :] + inc
        new = rhs(Y, U, V)
        defect = peak(new-raw)
        if defect <= 2e-14:
            break
        raw = new
    else:
        raise ArithmeticError('Picard iteration failed')
    r, phi, h, ru, rv, phiu, phiv = extract(Y, U, V)
    # Differentiate nodal radial derivatives for null constraints, and the
    # physical fields for the mixed residuals. Each panel uses its own traces.
    cu = peak((D/width)@ru - U[..., 1]*ru + r*phiu**2/2)
    cv = peak(rv@(D/VMAX).T - V[..., 1]*rv + r*phiv**2/2)
    def uv(field):
        return ((D/width)@field)@(D/VMAX).T
    def slopes(fu, fv, target):
        return max(peak(fu@(D/VMAX).T-target), peak((D/width)@fv-target))
    # Differentiating the mixed increments avoids roundoff amplification
    # from adding and then cancelling the boundary data. Retain both checks.
    Rrhs = np.exp(h)*(r*r-1)
    hrhs = (np.exp(h)+2*ru*rv)/(r*r)-phiu*phiv
    frhs = -(ru*phiv+rv*phiu)/r
    mixed_R = max(peak(uv(cross[..., 0])-Rrhs), slopes(U[...,0],V[...,0],Rrhs))
    mixed_h = max(peak(uv(cross[..., 1])-hrhs), slopes(U[...,1],V[...,1],hrhs))
    mixed_phi = slopes(phiu, phiv, frhs)
    diagnostics = dict(Cu=cu, Cv=cv, Ruv=mixed_R, huv=mixed_h, phiuv=mixed_phi,
                       naive_Ruv=peak(uv(r*r)-Rrhs), naive_huv=peak(uv(h)-hrhs),
                       naive_phiuv=peak(uv(phi)-frhs), seam=seam, defect=defect, steps=step)
    probes = (r, phi, h, ru, 2*r*rv, phiu, rv, phiv)
    corner = dict(zip(OUTPUTS+('rv', 'phiv'), (float(t[-1, -1]) for t in probes)))
    return (Y[-1], V[-1]), corner, diagnostics, U[-1,:,0]


def datum(row, key):
    return (float(row[key+'_lo'])+float(row[key+'_hi']))/2


def segments(row):
    """Propagate the specified ray from z=0 and reverse into increasing u."""
    delta, eps, ell, v, b = (datum(row, key) for key in ('delta', 'eps', 'ell', 'v', 'b'))
    arcs = [(delta-eps, True), (eps, False), (ell, True), (1-delta-ell, False)]
    r, p = b, b*v
    pieces = []
    for length, active in arcs:
        if length == 0:
            continue
        if active:
            c, s = math.cos(length), math.sin(length)
            r, p = r*c+p*s, p*c-r*s
        else:
            r += length*p
        pieces.append((length, active, r, -p))
    return list(reversed(pieces))


def calculate(row, n):
    nodes, Q, D = operators(n)
    v = VMAX*nodes
    if row is None:
        name = 'static'
        pieces = [(1, False, None, None)]
        side = static(0, v, 1)
    else:
        name = row['case']
        pieces = segments(row)
        r0 = pieces[0][2]
        rv0 = datum(row, 'K0')/(2*r0)
        w = 1/(4*math.sqrt(2))
        c, s = np.cos(w*v), np.sin(w*v)
        side = pack(r0*c+rv0*s/w, v/4, rv0*c-w*r0*s, 0.25)
    maxima = {}
    phi0 = 0.0
    panels = 0
    for length, active, r0, p0 in pieces:
        count = math.ceil(4*length)
        width = length/count
        flux = math.sqrt(2) if active else 0
        for j in range(count):
            panels += 1
            t = width*(nodes+j)
            if row is None:
                bottom = static(t, 0, -1)
            else:
                if active:
                    c, s = np.cos(t), np.sin(t)
                    r, ru = r0*c+p0*s, p0*c-r0*s
                else:
                    r, ru = r0+p0*t, p0
                bottom = pack(r, phi0+flux*t, ru, flux)
            side, corner, diag, radial_slope = solve_panel(bottom, side, width, Q, D)
            for key, value in diag.items():
                maxima[key] = max(value, maxima.get(key, 0))
        phi0 += length*flux
    if row is None:
        angle = math.pi/4+(VMAX-1)/2
        r = math.sqrt(2)*math.sin(angle)
        rv = math.cos(angle)/math.sqrt(2)
        exact = [r, (1+VMAX)/math.sqrt(2), 0, -rv, 2*r*rv, 1/math.sqrt(2)]
        err = max(abs(corner[key]-z) for key, z in zip(OUTPUTS, exact))
    else:
        err = ''
    if row is None:
        root = K_at_root = leading = ''
    else:
        # r_u and R_u have the same sign. This interpolation is a
        # diagnostic only, with no interval/uniqueness guarantee.
        basis = ch.chebvander(2*nodes-1, n)
        poly = np.linalg.solve(basis, radial_slope)
        if not radial_slope[0] < 0 < radial_slope[-1]:
            raise ArithmeticError('Unbracketed crossing')
        lo, hi = -1., 1.
        for _ in range(55):
            mid = (lo+hi)/2
            if ch.chebval(mid, poly) < 0:
                lo = mid
            else:
                hi = mid
        root = (1+mid)*VMAX/2
        K_at_root = float(ch.chebval(mid, np.linalg.solve(basis,side[1][:,0])))
        b2 = datum(row,'b')**2
        leading = 2*b2*datum(row,'v')/(b2-1)
    return dict(case=name, degree=n, panels=panels, **corner, **maxima, exact_error=err,
                crossing=root, leading=leading, K_at_crossing=K_at_root)


def main():
    with Path(sys.argv[1]).open() as file:
        rows = {r['case']: r for r in csv.DictReader(file) if r['n']=='6'}
    failures = []
    writer = None
    for row in (None, rows['half'], rows['endpoint']):
        previous = None
        for n in ORDERS:
            data = calculate(row, n)
            data['change'] = '' if previous is None else max(
                abs(previous[k]-data[k]) for k in OUTPUTS)
            if writer is None:
                writer = csv.DictWriter(sys.stdout, fieldnames=data, lineterminator='\n')
                writer.writeheader()
            writer.writerow(data)
            previous = data
        if (data['change'] > 1e-10 or (row is None and data['exact_error'] > 1e-10)
                or max(data[k] for k in ('Cu','Cv','Ruv','huv','phiuv')) > 1e-8):
            failures.append(data['case'])
    if failures:
        raise ArithmeticError('Thresholds exceeded: '+str(failures))


if __name__ == '__main__':
    main()
