"""Short ingoing scalar pulse with Lambda=1/72, up to v=R only.

Run python3 -B analysis/cosmic_pulse.py with NumPy. Units 8 pi G=c=1.
The areal coordinate on the initial slice satisfies (u,v)=(-r,r), also
in the unperturbed de Sitter core.  The outer vacuum has Kottler mass M.
The pulse starts at R-w and ends at the static radius R=6. Here A is
the outgoing characteristic from R-w. On the last ingoing
slice dm_layer=M-m(A), dm_core=m(A)-m(3) and dm=M-m(3) are integrated
directly. Use them instead of subtracting the rounded masses. maxphi is
over r>=3 on that slice. Fstar is at u=3. Neither an asymptotic flux nor
the event horizon is computed. Grid differences are numerical diagnostics.
"""

import csv
from math import comb, log, pi, sqrt
from pathlib import Path

import numpy as np

if __package__:
    from . import pulse_collapse as pc
else:
    import pulse_collapse as pc

OUTPUT = Path(__file__).resolve().parents[1] / "data" / "cosmic-pulse.csv"
R, M, H2 = 6., 1., 1/216
L = log(5/3)
FIELDS = ("profile k w beta Cm Ck Fstar m3 mA dm_layer dm_core dm maxphi "
          "rmax phi3 dm_scaled core_scaled maxphi_scaled d_dm_layer "
          "d_dm_core d_maxphi residual").split()


def vacuum(r):
    return 1-H2*r**2


def core(u, start):
    """On v=R-w, 2 X(rho)=X(R-w)-X(u), X'(r)=1/(1-H^2 r^2)."""
    H = sqrt(H2)
    rho = np.tanh((np.arctanh(H*start)-np.arctanh(H*u))/2)/H
    return rho, -.5*vacuum(rho)/vacuum(u)


def profile(parts, lengths):
    """Successive lobes have fractions parts of the derivative energy."""
    lengths = np.array(lengths)/sum(lengths)
    shares = np.asarray(parts)
    assert abs(shares.sum()-1) < 1e-14
    amps = (-1.)**np.arange(len(parts))*np.sqrt(R*L*lengths*shares/pc.DG)
    return lengths, shares, amps


def J(s):
    """Integral from 0 to s of g'^2/D via a finite Fourier expansion."""
    result = s.copy()
    for k in range(1, 7):
        c = (4*comb(10, 5-k) if k <= 5 else 0) - comb(12, 6-k)
        result += ((-1)**k*c/(84*pi*k))*np.sin(2*pi*k*s)
    return result


def moments(form, nodes):
    """Independent Gaussian integration of Cm=int kappa*mu*f and Ck=int kappa*f."""
    s, weights = nodes
    j, g = J(s), np.sin(pi*s)**6
    cm, ck, offset = 0., 0., 0.
    for length, share, amp in zip(*form):
        phase = L*(offset+share*j)
        cm += length*amp*(weights @ (g*np.expm1(phase)))*R/4
        ck += length*amp*(weights @ (g*np.exp(phase)))/(2*vacuum(R))
        offset += share
    return cm, ck


def profiles(nodes):
    def pair(a):
        return profile((a, 1-a), (1, 1))

    lo, hi = .5, 1.
    assert moments(pair(lo), nodes)[0] < 0 < moments(pair(hi), nodes)[0]
    for _ in range(54):
        mid = (lo+hi)/2
        if moments(pair(mid), nodes)[0] < 0:
            lo = mid
        else:
            hi = mid
    # With equal derivative energies, exp(I) multiplies successive lobes
    # by q. The signed areas q,-(1+q),1 annihilate both (1,1,1) and
    # (1,q,q^2). Their absolute values are proportional to length^(3/2).
    q = (5/3)**(1/3)
    dual = profile((1/3,)*3, (q**(2/3), (1+q)**(2/3), 1))
    print(f"Mass cancellation: a={mid:.16g}, dual lengths={dual[0].tolist()}")
    return {"symmetric": pair(.5), "mass": pair(mid), "dual": dual}


def initial(t, form, w):
    f, fp = np.zeros_like(t), np.zeros_like(t)
    start = 0.
    for length, _, amp in zip(*form):
        mask = (t > start) & (t < start+length)
        angle = pi*(t[mask]-start)/length
        sine = np.sin(angle)
        f[mask] = amp*sine**6
        fp[mask] = amp*6*pi/length*sine**5*np.cos(angle)
        start += length
    f[-1] = fp[-1] = 0.
    r, dt = R+w*(t-1), t[1]-t[0]
    source = (fp-w*f/(2*r))**2+(w*f/(2*r))**2
    exponent = pc.forward(source/r, dt)

    def mass(beta):
        factor = np.exp(beta**2*exponent)
        return .5*beta**2*pc.forward(factor*source*vacuum(r), dt)/factor

    lo, hi = .5, 1.5
    assert mass(lo)[-1] < M < mass(hi)[-1]
    for _ in range(54):
        beta = (lo+hi)/2
        if mass(beta)[-1] < M:
            lo = beta
        else:
            hi = beta
    ms = mass(beta)
    assert abs(ms[-1]-M) < 1e-13
    ms[-1] = M
    F = vacuum(r)-2*ms/r
    assert F.min() > 0
    return beta, beta*f, ms[:, None], .5/F[:, None]


def evolve(t, w, ms, ks, left, layer):
    """Integral iteration, with P=psi_u/w^1.5, W=psi/sqrt(w), p0=p/sqrt(w).

    Integrate ell=ln(kappa/kappa_S) and exp(ell)*(m_S-m)/w radially
    from the spacelike boundary. The second region starts on ray A.
    """
    dt = t[1]-t[0]
    if layer:
        # z=(-u-R+w)/w <= t, starting at z=t on the initial slice.
        rho, nu0 = R+w*(t-1), -.5
        edge = 0

        def radial(a):
            return pc.triangle(a, w*dt)

        def time(a):
            return pc.triangle_time(a, dt)
    else:
        u = np.linspace(-R+w, 3., 3*(len(t)-1)//2+1)
        rho, nu0 = core(u, R-w)
        edge = -1

        def radial(a):
            return pc.forward(a, u[1]-u[0])

        def time(a):
            return pc.forward(a.T, dt).T

    W0, log0, mass0, r0 = left
    dr = dn = P = np.zeros((len(t), len(rho)))
    for _ in range(24):
        r, nu = rho+w*dr, nu0+w*dn
        W = W0+w*radial(P)
        p0 = w*P-nu*W/r
        coef = p0**2/(4*nu)
        ell = log0+2*w*radial(coef/r)
        ratio = np.exp(ell)
        kap = ks*ratio
        weighted = mass0-radial(ratio*coef*(vacuum(r)-2*ms/r))
        mass = ms-w*weighted/ratio
        F = vacuum(r)-2*mass/r
        rate = 2*nu*kap*(mass/r**2-H2*r)
        dr1, dn1, P1 = time(kap*F), time(rate), time(rate*W/r)
        diff = max(np.max(abs(dr1-dr)), np.max(abs(dn1-dn)), np.max(abs(P1-P)))
        if diff < 2e-15:
            break
        dr, dn, P = dr1, dn1, P1
    else:
        raise ArithmeticError("Volterra iteration did not converge")
    assert nu.max() < 0 and kap.min() > 0
    delta = r-r0-radial(nu)
    if layer:
        delta = np.tril(delta)
    residual = np.max(abs(delta))
    trace = tuple(a[:, edge, None].copy() for a in (W, ell, weighted, r))
    if layer:
        loss = w*weighted[-1]/ratio[-1]
    else:
        # A second integrating factor identity with reference mass m(A).
        ma = mass[-1, 0]
        source = ratio[-1]*coef[-1]*(vacuum(r[-1])-2*ma/r[-1])
        loss = -w*radial(source)/ratio[-1]
    row = (r[-1].copy(), loss, sqrt(w)*W[-1]/r[-1], p0[-1].copy())
    return trace, row, F[-1, -1], residual


def solve(name, form, k, n):
    w = 2.**(-k)
    t = np.linspace(0., 1., n+1)
    beta, f, ms, ks = initial(t, form, w)
    sigma = (f[:, None], 0., 0., R+w*(t[:, None]-1))
    edge, layer, _, res1 = evolve(t, w, ms, ks, sigma, True)
    _, inside, Fstar, res2 = evolve(t, w, ms, ks, edge, False)
    inner = tuple(a[::-1] for a in inside)
    r, loss, phi, _ = inner
    assert r[0] < 3 < r[-1] and Fstar < 0
    dm_core = pc.interpolate(r, loss, 3.)
    dm_layer = layer[1][0]
    assert dm_core > 0 and dm_layer > 0
    dm = dm_core+dm_layer
    maxphi, rmax = max(pc.maximum(inner, 3.), pc.maximum(layer, 3.))
    dual = name == "dual"
    return dict(profile=name, k=k, w=w, beta=beta, Fstar=Fstar, m3=M-dm,
                mA=M-dm_layer, dm_layer=dm_layer, dm_core=dm_core, dm=dm,
                maxphi=maxphi, rmax=rmax, phi3=pc.interpolate(r, phi, 3.),
                dm_scaled=dm/w**(4 if dual else 3),
                core_scaled=dm_core/w**(5 if dual else 3),
                maxphi_scaled=maxphi/w**(2.5 if dual else 1.5),
                residual=max(res1, res2))


def main():
    x, weights = np.polynomial.legendre.leggauss(80)
    nodes = ((x+1)/2, weights/2)
    rows = []
    for name, form in profiles(nodes).items():
        cm, ck = moments(form, nodes)
        print(f"{name}: Cm={cm:.14g}, Ck={ck:.14g}", flush=True)
        if name != "symmetric":
            assert abs(cm) < 1e-15
        if name == "dual":
            assert abs(ck) < 1e-15
        for k in pc.EXPONENTS:
            low = solve(name, form, k, 512)
            high = solve(name, form, k, 1024)
            high.update(Cm=cm, Ck=ck)
            for key in ("dm_layer", "dm_core", "maxphi"):
                high["d_"+key] = abs(high[key]-low[key])
            rows.append(high)
            print(f"k={k:2d} dm_scaled={high['dm_scaled']:.8g} "
                  f"maxphi_scaled={high['maxphi_scaled']:.8g} "
                  f"rel.diff. core={high['d_dm_core']/high['dm_core']:.3g} "
                  f"maxphi={high['d_maxphi']/high['maxphi']:.3g}", flush=True)
    with OUTPUT.open("w", newline="", encoding="utf-8") as dest:
        writer = csv.DictWriter(dest, fieldnames=FIELDS, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    main()
