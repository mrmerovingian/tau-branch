"""Spherical Einstein--massless-scalar evolution of an initially ingoing pulse.

Units 8 pi G=c=1.  Run python3 -B analysis/pulse_collapse.py with NumPy.
Integrate the regular short-pulse region in double-null coordinates, from
the spacelike data (-r,r) up to v=R+w.  This is not an event-horizon finder.

Fmin at u=3, ra at F=0, and maxphi on r>=ra are evaluated at v=R+w.
dm is M-m(ra), split into dm_inner for u>=-R and dm_layer for u<=-R.
Use dm, not 1-ra/2, when the radius rounds to 2.  Fstar and absphi_star
are measured at u=3, v=R+7w/8.  residual checks the integral r_u=nu.
Columns d_* compare grids, not rigorous bounds on discretization errors.
The number BALANCED approximates a root; the predicted enhanced powers
refer to the exact root, not to arbitrary widths at fixed rounded a.
"""

import csv
from math import log, pi, sqrt
from pathlib import Path

import numpy as np

OUTPUT = Path(__file__).resolve().parents[1] / "data" / "pulse-collapse.csv"
R = 6.
M = 1.
UMIN = -R
UMAX = 3.
DG = 189*pi**2/256
AMPLITUDE = sqrt(R*log(1.5)/(2*DG))
BALANCED = .8500843280953336
EXPONENTS = (3, 4, 5, 6, 7, 8, 9, 10, 12, 14)
FIELDS = ("a k w beta Fmin ra dm dm_inner dm_layer maxphi rmax phi3 "
          "Fstar absphi_star dm_scaled maxphi_scaled d_dm d_maxphi "
          "d_Fstar residual").split()

# Cell integrals for the degree-five interpolant, left endpoint stencils.
W0 = np.array([475., 1427., -798., 482., -173., 27.])/1440
W1 = np.array([-27., 637., 1022., -258., 77., -11.])/1440


def short_weights(n):
    """Exact on polynomials up to degree n for a row with only n+1 nodes."""
    steps = np.arange(n+1, dtype=float)
    powers = np.arange(1, n+2)
    return np.linalg.solve(np.vander(steps, n+1, increasing=True).T,
                           (np.diff(steps[:, None]**powers, axis=0)/powers).T).T


SHORT = [short_weights(i) for i in range(5)]


def cells(a):
    """Integrals per unit cell along the final coordinate."""
    out = np.empty_like(a[..., :-1])
    out[..., 0] = a[..., :6] @ W0
    out[..., 1] = a[..., :6] @ W1
    out[..., 2:-2] = (11*(a[..., :-5]+a[..., 5:])
                       - 93*(a[..., 1:-4]+a[..., 4:-1])
                       + 802*(a[..., 2:-3]+a[..., 3:-2]))/1440
    out[..., -2] = a[..., :-7:-1] @ W1
    out[..., -1] = a[..., :-7:-1] @ W0
    return out


def forward(a, step):
    out = np.empty_like(a)
    out[..., 0] = 0.
    np.cumsum(cells(a), axis=-1, out=out[..., 1:])
    out *= step
    return out


def triangle(a, step):
    """On row i integrate z=j..i for all j<=i, without extrapolating.

    t=(v-R)/w, z=(-u-R)/w.  Row i starts on the Cauchy data at j=i.
    The right endpoint stencils adapt to the moving diagonal.  Arguments
    above the diagonal never enter the output in the physical triangle.
    """
    seg = cells(a)
    i = np.arange(5, len(a))
    stencil = a[i[:, None], i[:, None]-np.arange(6)]
    seg[i, i-1] = stencil @ W0
    seg[i, i-2] = stencil @ W1
    for j in range(1, 5):
        seg[j, :j] = SHORT[j] @ a[j, :j+1]
    seg = np.tril(seg, -1)
    out = np.empty_like(a)
    out[:, -1] = 0.
    np.cumsum(seg[:, ::-1], axis=1, out=out[:, -2::-1])
    out *= step
    return out


def triangle_time(a, step):
    # Each fixed-z characteristic is born at t=z.
    return triangle(a.T[::-1, ::-1], step).T[::-1, ::-1]


def initial(t, a, width):
    """Solve the initial constraint via its integrating factor, tune m(1)=M."""
    angle = np.pi*2*t
    fac = AMPLITUDE*np.where(t <= .5, sqrt(a), -sqrt(1-a))
    sine = np.sin(angle)
    sine[::(len(t)-1)//2] = 0.
    f = fac*sine**6
    fp = fac*12*np.pi*sine**5*np.cos(angle)
    r = R+width*t
    s = width*f/(2*r)
    source = (fp-s)**2 + s**2
    dt = t[1]-t[0]
    weight = forward(source/r, dt)

    def mass(beta):
        e = np.exp(beta**2*weight)
        return beta**2/2*forward(e*source, dt)/e

    lo, hi = .5, 1.5
    assert mass(lo)[-1] < M < mass(hi)[-1]
    for _ in range(54):
        beta = .5*(lo+hi)
        if mass(beta)[-1] < M:
            lo = beta
        else:
            hi = beta
    m = mass(beta)
    assert abs(m[-1]-M) < 1e-13
    m[-1] = M
    return beta, beta*f, m, 1/(2*(1-2*m/r))


def region(t, width, radius, ms, ks, boundary, triangular):
    """Volterra iteration in the Cauchy triangle or the main rectangle.

    Use Y=psi_u/w^(3/2), W=psi/sqrt(w), P=p/sqrt(w), ell=ln(kappa/kappa_S),
    d=(m_S-m)/w. The exact equation for exp(ell)*d avoids subtraction of
    nearly equal masses at the marginal sphere. All arrays have time on
    axis 0, and increasing z (triangle) or u (rectangle) on axis 1.
    """
    dt = t[1]-t[0]
    if triangular:
        def rad(a):
            return triangle(a, width*dt)

        def evolve(a):
            return triangle_time(a, dt)

        edge = 0
    else:
        def rad(a):
            return forward(a, (UMAX-UMIN)/(len(radius)-1))

        def evolve(a):
            return forward(a.T, dt).T

        edge = -1

    left_W, left_log, left_mass, left_r = boundary
    acc = np.zeros((len(t), len(radius)))
    speed = acc
    Y = acc
    for _ in range(24):
        r = radius + width*speed
        nu = -.5 + width*acc
        W = left_W + width*rad(Y)
        P = width*Y - nu*W/r
        coef = P**2/(4*nu)
        ell = left_log + 2*width*rad(coef/r)
        ratio = np.exp(ell)
        kap = ks*ratio
        weighted = left_mass - rad(ratio*coef*(1-2*ms/r))
        d = weighted/ratio
        m = ms-width*d
        F = 1-2*m/r
        rate = 2*nu*kap*m/r**2
        change = evolve(kap*F)
        slope = evolve(rate)
        update = evolve(rate*W/r)
        defect = max(np.max(abs(change-speed)), np.max(abs(slope-acc)),
                     np.max(abs(update-Y)))
        if defect < 2.e-15:
            break
        speed, acc, Y = change, slope, update
    else:
        raise ArithmeticError("Volterra iteration has not converged")
    err = (r-left_r)-rad(nu)
    if triangular:
        # Only z<=t belongs to the physical triangle.
        err = np.tril(err)
    residual = np.max(abs(err))
    assert nu.max() < 0 and kap.min() > 0.
    trace = tuple(a[:, edge, None].copy() for a in (W, ell, weighted, r))
    star = 7*(len(t)-1)//8
    check = F[star, -1], sqrt(width)*abs(W[star, -1])/r[star, -1]
    if triangular:
        drop = d[-1]
    else:
        # Compute (m_A-m)/w afresh with m_A as reference, avoiding loss of
        # precision when the triangular part dominates the total deficit.
        ma = M - width*d[-1, 0]
        drop = -rad(ratio[-1]*coef[-1]*(1-2*ma/r[-1]))/ratio[-1]
    row = (r[-1].copy(), drop.copy(), sqrt(width)*W[-1]/r[-1], P[-1].copy())
    return trace, row, check, residual


def interpolate(x, y, point):
    start = min(max(0, np.searchsorted(x, point)-3), len(x)-6)
    nodes, values = x[start:start+6], y[start:start+6]
    if np.any(nodes == point):
        return values[nodes == point][0]
    den = nodes[:, None]-nodes[None, :]
    np.fill_diagonal(den, 1.)
    coeff = 1/(np.prod(den, axis=1)*(point-nodes))
    return (coeff @ values)/sum(coeff)


def maximum(row, lower):
    """Candidates for max |phi| in the exterior: endpoints and p=r phi_u=0."""
    r, _, field, P = row
    assert np.all(np.diff(r) > 0)
    start = max(r[0], lower)
    candidates = [start, r[-1]]
    for i in np.flatnonzero(P[:-1]*P[1:] < 0):
        left, right = r[i:i+2]
        if right <= start:
            continue
        for _ in range(50):
            mid = .5*(left+right)
            if interpolate(r, P, mid)*P[i] < 0:
                right = mid
            else:
                left = mid
        if mid > start:
            candidates.append(mid)
    i = np.searchsorted(r, start)
    candidates.append(r[i+np.argmax(abs(field[i:]))])
    return max((abs(interpolate(r, field, pos)), pos) for pos in candidates)


def solve(k, a, n):
    width = 2.**(-k)
    t = np.linspace(0., 1., n+1)
    beta, f, ms, ks = initial(t, a, width)
    ms, ks = ms[:, None], ks[:, None]
    sigma = (f[:, None], 0., 0., R+width*t[:, None])
    edge, layer, _, res_layer = region(t, width, R+width*t, ms, ks, sigma, True)
    u = np.linspace(UMIN, UMAX, 3*n//2+1)
    _, base, star, res_base = region(t, width, (R-u)/2, ms, ks, edge, False)
    inner = tuple(v[::-1] for v in base)
    r, drop, phi, _ = inner
    dm_layer = width*layer[1][0]
    # F=0 iff r_a=2m(r_a). Near that point solve for the mass loss itself.
    ra = 2*M
    for _ in range(8):
        dm_inner = width*interpolate(r, drop, ra)
        dm = dm_layer+dm_inner
        ra = 2*(M-dm)
    assert 0 < dm < M and dm_inner > 0 and dm_layer > 0
    assert r[0] < ra < 3 < r[-1]
    maxphi, rmax = max(maximum(inner, ra), maximum(layer, ra))
    Fmin = 1-2*(M-dm_layer-width*drop[0])/r[0]
    return dict(a=a, k=k, w=width, beta=beta, Fmin=Fmin, ra=ra,
                dm=dm, dm_inner=dm_inner, dm_layer=dm_layer,
                maxphi=maxphi, rmax=rmax, phi3=interpolate(r, phi, 3.),
                Fstar=star[0], absphi_star=star[1],
                dm_scaled=dm/width**(4 if a == BALANCED else 3),
                maxphi_scaled=maxphi/width**(2.5 if a == BALANCED else 1.5),
                residual=max(res_base, res_layer))


def main():
    rows = []
    for a in (.5, BALANCED):
        for k in EXPONENTS:
            coarse = solve(k, a, 512)
            fine = solve(k, a, 1024)
            assert fine["Fmin"] < 0 and fine["Fstar"] < 0
            assert fine["residual"] < 2e-11
            for key in ("dm", "maxphi", "Fstar"):
                fine["d_"+key] = abs(fine[key]-coarse[key])
            print(f"a={a:.6f} k={k:2d} scaled dm={fine['dm_scaled']:.9g} "
                  f"scaled max={fine['maxphi_scaled']:.9g} "
                  f"relative differences {fine['d_dm']/fine['dm']:.2g}, "
                  f"{fine['d_maxphi']/fine['maxphi']:.2g} "
                  f"residual {fine['residual']:.2g}", flush=True)
            rows.append(fine)
    with OUTPUT.open("w", newline="", encoding="utf-8") as dest:
        writer = csv.DictWriter(dest, fieldnames=FIELDS, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    main()
