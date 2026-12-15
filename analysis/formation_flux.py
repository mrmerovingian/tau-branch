"""Schwarzschild M=1. Separate the absorbed and radiated linear energies.

Run python3 -B analysis/formation_flux.py with NumPy. No input tables.

Set F=1-2/r, x=r+2 log(r/2-1), y=x(6)+s/2-x, U=F/r^3.
At fixed y the wave satisfies psi_sy=-U psi, psi(s,0)=0.
E=(psi_y^2+2 U psi^2)/4 obeys E_s=-(U psi^2/4+psi_s^2/2)_y.
The flux at y=infinity is Q'=psi_s(H)^2/2. Integrating on y>=0 gives
Q(s)+integral E(s)=J=113/58320. Initial psi_s(H)=1/81.

The table contains numerical approximations, not interval enclosures.
"tail" applies a continuum bound to the numerical solution at finite s.
The bound itself does not account for discretization. The grid ends far
down the horizon, where U is exponentially small. All quadratures use
closed seven-node panels. dy is a quarter of an RK4 time step, so every
stage samples the potential at existing grid points.
"""

import csv
from fractions import Fraction
from math import ceil, exp, log, sqrt
from pathlib import Path

import numpy as np


OUTPUT = Path(__file__).resolve().parents[1] / 'data' / 'formation-flux.csv'
J = 113 / 58320
X6 = 6 + 2 * log(2)
TIMES = (0, 4, 8, 16, 32, 64, 128, 256, 512)
RESOLUTIONS = (8, 16, 32, 64)


def initial_coefficients():
    """Integrate F(3/r^3-1/(36r))^2/4 and -psi/r^3 exactly."""
    def moment(n):
        return (Fraction(1, 2**(n-1)) - Fraction(1, 6**(n-1)))/(n-1)

    def weighted(n):
        return moment(n) - 2*moment(n+1)

    energy = (9*weighted(6)-weighted(4)/6+weighted(2)/36**2)/4
    assert energy == Fraction(113, 58320) and float(energy) == J
    assert moment(5) - moment(3)/36 == Fraction(1, 81)


def panel_matrix():
    """Integrated Lagrange interpolants for six unit subintervals."""
    # The nodes are -3,...,3 to keep the Vandermonde condition modest.
    z = np.arange(-3., 4.)
    p = np.arange(7)
    moments = (z[1:, None]**(p+1) - (-3.)**(p+1)) / (p+1)
    mat = np.linalg.solve(z**p[:, None], moments.T).T
    assert np.max(np.abs(mat @ (z[:, None]**p) - moments)) < 1.e-10
    assert np.allclose(mat[-1], np.array([41, 216, 27, 272, 27, 216, 41])/140,
                       rtol=0., atol=1.e-13)
    return mat


class Grid:
    def __init__(self, n, duration, buffer=96):
        self.n = n
        self.dy, self.ds = 1/n, 4/n
        count = 6 * ceil((X6 + duration/2 + buffer) * n/6)
        self.ymax = count/n
        self.panels = panel_matrix() * self.dy
        self.weights = np.resize(self.panels[-1, :6], count+1)
        self.weights[6:-1:6] += self.panels[-1, 6]
        self.weights[-1] = self.panels[-1, 6]
        self.y = np.arange(count+1) * self.dy

        # xi=(r-2)/2 solves xi+log(xi)=x/2-1. Solve in log(xi)
        # to retain the small F at the left end of the tortoise line.
        self.offset = duration*n//2
        target = (X6 + duration/2 - np.arange(count+1+self.offset)/n)/2 - 1
        ell = np.minimum(target, np.log(np.maximum(1., target)))
        for _ in range(8):
            xi = np.exp(ell)
            ell -= (ell + xi - target)/(1 + xi)
        xi = np.exp(ell)
        assert np.max(np.abs(ell+xi-target)) < 2.e-12
        self.r = 2*(1+xi)
        self.F = xi/(1+xi)
        self.U = self.F/self.r**3
        assert abs(self.r[self.offset]-6) < 1.e-13
        # At the continuum level |psi| <= 2 sqrt(J y) by energy.
        # U <= exp((X6+s/2-y)/2-1)/8. This bounds the truncated
        # integral of U psi at the horizon. No right boundary data
        # enter the equation at any smaller y.
        Y = self.ymax
        omitted = sqrt(J)/2 * (sqrt(Y)+1/sqrt(Y)) * exp((X6+duration/2-Y)/2-1)
        assert sqrt(2*J*duration)*omitted + duration*omitted**2/2 < 1.e-19
        # For y >= Y, U <= c exp(-(y-Y)/2) and
        # |psi_y| <= 2 c exp(-(y-Y)/2)(1+duration sqrt(J y)).
        c = exp((X6+duration/2-Y)/2-1)/8
        self.far_energy = (2*c*c*(1 + duration**2*J*(Y+1)) + 4*J*c*(Y+2))
        assert self.far_energy < 1.e-19

    def primitive(self, f):
        """Integral from y=0 at every grid point."""
        # Consecutive panels share one endpoint. This view is read-only.
        blocks = np.lib.stride_tricks.sliding_window_view(f, 7)[::6]
        local = blocks @ self.panels.T
        local[1:] += np.cumsum(local[:-1, -1])[:, None]
        ans = np.empty_like(f)
        ans[0] = 0.
        ans[1:] = local.ravel()
        return ans

    def rhs(self, q, start):
        dq = -self.U[start:start+q.size]*self.primitive(q)
        return dq, 0.5*float(np.sum(self.weights*dq))**2

    def tail_bound(self, psi, density, start):
        """Estimate Q(infinity)-Q(s) from an exact continuum time slice.

        For y<=cut and all later times, r >= R+(t-s)*F(R)/2, where
        R=r(s,cut). Write B=exp(cut/(F(R)R^2))*integral_0^cut |psi(s,y)|dy.
        Gronwall gives ||psi(t)||_1<=B there. At cut, |psi_t|<=B/r^3
        and |psi(t)|<=|psi(s)|+B/(F(R)R^2). The integral of U at cut is
        exactly 1/R^2. Integrate the energy identity on [cut,infinity).
        Minimize this bound only over the common panel endpoints.
        """
        end = start+psi.size
        r = self.r[start:end:6]
        F = self.F[start:end:6]
        y = self.y[::6]
        valid = r >= 5
        radius, lapse, cut = r[valid], F[valid], y[valid]
        modulus = self.primitive(np.abs(psi))[::6][valid]
        # Integrate from the right to avoid subtraction of large energies.
        inner = self.primitive(density[::-1])[::-6][valid]
        scale = 1/(lapse*radius**2)
        b = modulus*np.exp(cut*scale)
        upper = (inner + self.far_energy + b**2/(5*lapse*radius**5)
                 + (np.abs(psi[::6][valid])+b*scale)**2/(4*radius**2))
        i = int(np.argmin(upper))
        return float(upper[i]), float(cut[i])

    def run(self, times):
        start = self.offset
        q = -2*self.F[start:]/self.r[start:]**3
        absorbed = 0.
        assert abs(np.sum(self.weights)-self.ymax) < 2.e-12
        assert np.max(np.abs(self.primitive(q) -
                             (1/36-1/self.r[start:]**2))) < 1.e-8
        for step in range(round(times[-1]/self.ds)+1):
            time = step*self.ds
            a1, h1 = self.rhs(q, start)
            if time in times:
                psi = self.primitive(q)
                density = (q**2+2*self.U[start:start+q.size]*psi**2)/4
                remaining = float(np.sum(self.weights*density))
                derivative = float(np.sum(self.weights*a1))
                if step == 0:
                    assert abs(derivative-1/81) < 1.e-9
                defect = remaining + absorbed - J
                tail, cut = self.tail_bound(psi, density, start)
                yield (self.n, self.dy, self.ds, time, self.ymax, absorbed,
                       J-absorbed, remaining, defect, derivative, tail, cut)
            if time == times[-1]:
                break
            a2, h2 = self.rhs(q + self.ds/2*a1, start-1)
            a3, h3 = self.rhs(q + self.ds/2*a2, start-1)
            a4, h4 = self.rhs(q + self.ds*a3, start-2)
            q += self.ds/6*(a1+2*a2+2*a3+a4)
            absorbed += self.ds/6*(h1+2*h2+2*h3+h4)
            start -= 2


def main():
    initial_coefficients()
    rows = []
    history = []
    for n in RESOLUTIONS:
        run = list(Grid(n, TIMES[-1]).run(TIMES))
        assert all(abs(row[8]) < 1.e-10*(8/n)**4 + 2.e-16 for row in run)
        assert all(0 <= row[5] < J for row in run)
        assert all(a[5] <= b[5] for a, b in zip(run, run[1:]))
        rows.extend(run)
        history.append([row[5] for row in run])
        print(f'n={n:2d}  Q={run[-1][5]:.15g}  J-Q={run[-1][6]:.15g}  '
              f'defect={run[-1][8]:.2g}  tail={run[-1][10]:.2g}', flush=True)
    errors = np.max(np.abs(np.diff(history, axis=0)), axis=1)
    assert np.all(errors[:-1] > 12*errors[1:])
    assert abs(history[-1][-1] - history[-2][-1]) < 3.e-14
    assert rows[-1][10] < 2.e-11
    with OUTPUT.open('w', newline='', encoding='ascii') as stream:
        out = csv.writer(stream, lineterminator='\n')
        out.writerow('n dy ds s ymax q j_minus_q remaining defect dpsi_h tail cut'.split())
        out.writerows(rows)


if __name__ == '__main__':
    main()
