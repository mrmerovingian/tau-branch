"""Outgoing Einstein--massless-scalar shell in advanced areal gauge.

Run python3 -B analysis/silent_shell.py with NumPy.  Units 8 pi G=c=1,
2 m0=1.  No field beyond the characteristic initially at r=2N, b(infty)=1.
The letter z labels rays 2 r(0)/N, B is the metric coefficient b.  The
direct-pulse calculation stops at v=5N and uses no data from inside the
ray z=2. A separate run to v=1.5N includes rays down to z=3/8.
"""

import csv
from math import sqrt
from pathlib import Path

import numpy as np

OUTPUT = Path(__file__).resolve().parents[1] / "data" / "silent-shell.csv"
FIELDS = ("N M tau integral samples discrete limit dm dm_flux residual "
          "d_integral d_discrete d_dm").split()
SIZES = (32, 64, 128, 256, 512, 1024)
M0 = .5


def profile(t):
    # This function is evaluated only on the support [1,2].
    a = np.pi*(t-1)
    s = np.sin(a)
    s[[0, -1]] = 0.
    return s**6, 6*np.pi*s**5*np.cos(a)


def segment_integrals(f, step):
    """Each successive cell, integrating the degree-five local interpolant."""
    w = np.empty(len(f)-1)
    w[0] = (475, 1427, -798, 482, -173, 27) @ f[:6]
    w[1] = (-27, 637, 1022, -258, 77, -11) @ f[:6]
    w[2:-2] = (11*(f[:-5]+f[5:]) - 93*(f[1:-4]+f[4:-1])
                + 802*(f[2:-3]+f[3:-2]))
    w[-2] = (-27, 637, 1022, -258, 77, -11) @ f[:-7:-1]
    w[-1] = (475, 1427, -798, 482, -173, 27) @ f[:-7:-1]
    return (step/1440)*w


def tail(f, dz):
    result = np.empty_like(f)
    result[-1] = 0.
    np.cumsum(segment_integrals(f, dz)[::-1], out=result[-2::-1])
    return result


def proper_samples(tau, u):
    """Interpolate the field in proper time on local six-point stencils."""
    assert np.all(np.diff(tau) > 0)
    targets = np.arange(int(tau[-1])+1, dtype=float)
    start = np.clip(np.searchsorted(tau, targets)-3, 0, len(tau)-6)
    grid = start[:, None] + np.arange(6)
    t = tau[grid]
    value = np.zeros_like(targets)
    for i in range(6):
        term = u[grid[:, i]]
        for j in range(6):
            if i != j:
                term *= (targets - t[:, j])/(t[:, i] - t[:, j])
        value += term
    return value


def fixed_radius_sample(R, values):
    """Local fifth-degree interpolation to R=1 on the returning wave."""
    j = int(np.searchsorted(R, 1.0))
    assert 3 <= j <= len(R)-3
    pos = R[j-3:j+3]
    factors = [(1-pos)/(p-pos+np.asarray(pos == p, float)) for p in pos]
    coeff = np.array([np.prod(np.delete(row,i)) for i,row in enumerate(factors)])
    return [float(a[j-3:j+3] @ coeff) for a in values]


def solve(N, k, frames=None, reflected=False, readings=None):
    """RK4 in x=v/N on rays z with label step 1/(2k), x step 1/k.

    State: R=r/N, J=R_z, p=psi/sqrt(N), y=sqrt(N)*Y, cumulative flux.
    In these variables U=p/R=sqrt(N)*phi.  Along each ray m_x equals
    (p_x-lambda*U)^2/(2B), integrated as an independent fifth component.
    """
    dx, dz = 1/k, .5/k
    # Keep z=2 as an exact mesh point in both calculations.
    assert not (reflected and frames is not None)
    pad = 13*k//4 if reflected else 0
    z = np.linspace(2.-pad*dz, 4., 4*k+pad+1)
    p, y = (np.pad(a, (pad,0)) for a in profile(.5*z[pad:]))
    state = np.stack((.5*z, np.full_like(p, .5), p, y, np.zeros_like(p)))

    def metric(u):
        R, J, p, y, _ = u
        phi_scaled = p/R
        logB = -tail(J*(y-phi_scaled)**2/(2*N*R), dz)
        # d=N*(1-B) avoids cancellation at large N.
        d = -N*np.expm1(logB)
        return phi_scaled, np.exp(logB), d, tail(J*d, dz)

    # 2 r lambda = r - 2 M + I, I=int_r^infty (1-B) dr.
    # Fix the mass on the innermost ray at x=0; this determines constant M.
    _, B0, d0, I0 = metric(state)
    M = M0*B0[pad] + .5*(d0[pad]+I0[pad])
    assert 2*M < N

    def rhs(u, diagnostics=False):
        R, J, p, y, delivered = u
        U, B, d, I = metric(u)
        mB = M - .5*(R*d+I)
        speed = .5*(1-(2*M-I)/(N*R))
        c = mB/(N*R**2)  # N*lambda_r
        px = -tail(c*U*J, dz)
        flux = (px-speed*U)**2/(2*B)
        out = np.stack((speed, c*J, px, c*(U-y), flux))
        if diagnostics:
            assert np.min(J) > 0 and np.min(speed) > 0 and np.min(B) > 0
            return out, mB/B, B
        return out

    # On x=1+2*(4-z) the chronological index is i=k,...,5k.
    # d tau/(N dx)=sqrt(B J), hence phi^2 d tau=U^2 sqrt(B J) dx.
    last = 3*k//2 if reflected else 5*k
    clock = np.empty(last-k+1)
    field = np.empty_like(clock)
    residual, radial = 0., 0.
    slices = []
    for i in range(last+1):
        a, m, B = rhs(state, True)
        R, J, p, y, delivered = state
        if i == 0:
            initial = m.copy()
        residual = max(residual, float(np.max(abs(m-initial-delivered))))
        radial = max(radial, float(np.max(abs(p+tail(J*y, dz)))))
        if i >= k and reflected:
            assert R[pad] > 1
            # d tau/dv=sqrt(2 b lambda); the outgoing fan contains the probe.
            clock[i-k], field[i-k] = fixed_radius_sample(R, [np.sqrt(2*B*a[0]),p/R])
        elif i >= k:
            j = 5*k-i
            clock[i-k] = sqrt(B[j]*J[j])
            field[i-k] = p[j]/R[j]
        if frames is not None and i % (k//32) == 0:
            point = (R[5*k-i], field[i-k]/sqrt(N)) if i>=k else (0., 0.)
            slices.append([N, i/k, R[0], R[2*k], R[-1], *point, delivered[0]])
        if i == last:
            break
        b = rhs(state + (.5*dx)*a)
        c = rhs(state + (.5*dx)*b)
        d = rhs(state + dx*c)
        state += (dx/6)*(a+2*b+2*c+d)

    tau = np.r_[0., N*np.cumsum(segment_integrals(clock, dx))]
    integral = np.sum(segment_integrals(field**2*clock, dx))
    data = proper_samples(tau, field/sqrt(N))
    if readings is not None:
        readings.extend(data)
        readings.append(tau[2*k])  # x=3, central null ray
    if frames is not None:
        cumulative = np.cumsum(data**2)
        for row in slices:
            i = round(k*(row[1]-1))
            row.extend([tau[i], int(tau[i])+1, cumulative[int(tau[i])]] if i>=0 else [0.,0,0.])
            frames.append(row)
    if reflected:
        assert np.all(field < 0)
        return dict(N=N, M=M, tau=tau[-1], integral=integral, samples=len(data),
                    discrete=data @ data, first=field[0]/sqrt(N), last=field[-1]/sqrt(N),
                    residual=residual, radial=radial)
    return dict(N=N, M=M, tau=tau[-1], integral=integral,
                samples=len(data), discrete=data @ data,
                dm=m[0]-M0, dm_flux=delivered[0], residual=residual,
                radial=radial)


def leading_limits(n):
    """Independent Gauss integrals at 1/N=0, with t=z/2 and R=t+x/2.

    The mass on an interior ray tends to m_star(t)-f(t)^2/(4R), by
    integrating (f'-f/R)^2/4 from 1 to t.  q is the limit of N*p(x,2);
    its derivative is minus the integral of m*f/R^3 over 1<=t<=2.
    Integrating first in x gives the explicit q used here.
    """
    a, w = np.polynomial.legendre.leggauss(n)
    t, wt = 1.5+.5*a, .5*w
    f = np.sin(np.pi*(t-1))**6
    phase = np.pi*(t[:, None]-1)*(a+1)/2
    fp = 6*np.pi*np.sin(phase)**5*np.cos(phase)
    m_star = M0 + (t-1)/8*((fp**2) @ w)
    x = 2.5*(a+1)
    R = t + .5*x[:, None]
    qx = -(R**-3 @ (wt*m_star*f)) + .25*(R**-4 @ (wt*f**3))
    q = (-(t**-2-R**-2) @ (wt*m_star*f)
         + (t**-3-R**-3) @ (wt*f**3)/6)
    mass = 1.25*(w @ (qx-q/(2+x))**2)
    # On the detector R=4.5-t and d tau/N=2*sqrt(2)*|dt|.
    signal = 2*sqrt(2)*(wt @ (f**2/(4.5-t)**2))
    return signal, mass


def main():
    rows, frames, echoes = [], [], []
    limit, mass_limit = leading_limits(80)
    assert np.allclose((limit, mass_limit), leading_limits(48), rtol=1e-12, atol=0)
    print(f"Limits: integral={limit:.14g}  N^2 dm={mass_limit:.14g}")
    for N in SIZES:
        trial_low, trial_high = [], []
        coarse = solve(N, 128, readings=trial_low)
        fine = solve(N, 256, frames, readings=trial_high)
        assert coarse["samples"] == fine["samples"]
        print(f"N={N}  mass residual {coarse['residual']:.3g} -> "
              f"{fine['residual']:.3g}  radial {coarse['radial']:.3g} -> "
              f"{fine['radial']:.3g}  N^2 dm_flux={N*N*fine['dm_flux']:.10g}")
        del fine["radial"]
        fine["limit"] = limit
        for label in ("integral", "discrete", "dm"):
            fine["d_"+label] = abs(fine[label]-coarse[label])
        rows.append(fine)
        low = solve(N, 128, reflected=True)
        high = solve(N, 256, reflected=True)
        assert high['samples']==low['samples'] and abs(high['M']-fine['M'])<1e-10
        for field in ('integral', 'discrete', 'tau'):
            high['d_'+field]=abs(low[field]-high[field])
        # Match the number of readings in the echo window. Centre the direct
        # window on the clock sample nearest the ray starting at 3N/2.
        def match(data):
            first = round(data[-1])-high['samples']//2
            samples = np.asarray(data[first:first+high['samples']])
            assert first>=0 and first+high['samples']<=len(data)-1
            return first, float(samples@samples)
        high['offset'],high['matched']=match(trial_high)
        offset, check=match(trial_low)
        assert offset==high['offset']
        high['d_matched']=abs(high['matched']-check)
        echoes.append(high)
        print('Echo', N, N**2*high['integral'], N**2*high['discrete'], high['d_discrete'])
    with OUTPUT.open("w", encoding="utf-8", newline="") as dest:
        writer = csv.DictWriter(dest, fieldnames=FIELDS, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    with OUTPUT.with_name('silent-echo.csv').open('w', encoding='utf-8',newline='') as out:
        writer=csv.DictWriter(out,fieldnames=list(echoes[0]),lineterminator='\n')
        writer.writeheader()
        writer.writerows(echoes)
    with OUTPUT.with_name("silent-slices.csv").open("w", encoding="utf-8", newline="") as dest:
        writer = csv.writer(dest, lineterminator="\n")
        writer.writerow("N x R_inner R_center R_outer R_probe phi_probe mass_flux tau count S".split())
        writer.writerows(frames)


if __name__ == "__main__":
    main()
