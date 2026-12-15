"""Independent proper-time evolution of the normals in phase-strata.md.

Run python3 -B tests/check_phase_clocks.py. No profile or clock code is
imported. The two background constants are checked to high precision in
check_phase_numbers.py. This is a convergence check, not an interval proof.
"""

import csv
from math import atan, exp, fsum, isclose, log, sqrt
from pathlib import Path


TABLE = Path(__file__).resolve().parents[1] / "data" / "phase-clocks.csv"
ZH = 1.04883724817773626715471724658658085
K_INF = 0.14156169623396884549972736779600873
BETA = 0.1


def velocity(state):
    """Evolve y=ln(z), Q=(1-A)/z², U=V/z³, V'=r², in proper time.

    Set f=r/z, h=r'. From (A/r²)'=-2z/r⁴,
      Q_y = 2 Q (h-f)/f + 2 (1-hf)/(z² f²).
    On the outgoing normal, dy/dτ = sqrt(Q) and U_y = f² - 3U.
    """
    y, Q, U = state
    z = exp(y)
    v = z*z
    dh = BETA * (v/(1+v))**2  # 1-h
    if z < 0.2:
        # 1-f = beta*z^4 * integral_0^1 t^4/(1+v*t²)^2 dt.
        # Avoid loss of significance in 1-hf near the regular centre.
        tail = 0.0
        for n in range(12, -1, -1):
            tail = (n+1)/(2*n+5) - v*tail
        df = BETA * v*v * tail
    else:
        df = BETA/2 * (2 - 3*atan(z)/z + 1/(1+v))
    f = 1-df
    speed = sqrt(Q)
    Qy = 2*(Q*(df-dh)/f + (df+dh*f)/(v*f*f))
    return (speed, speed*Qy, speed*(f*f-3*U))


def advance(state, dt):
    def shifted(k, fraction):
        return tuple(x + dt*fraction*v for x, v in zip(state, k))

    a = velocity(state)
    b = velocity(shifted(a, 0.5))
    c = velocity(shifted(b, 0.5))
    d = velocity(shifted(c, 1))
    return tuple(x + dt*(u+2*v+2*w+h)/6
                 for x, u, v, w, h in zip(state, a, b, c, d))


def trajectory(step):
    # The normal flow is autonomous. One orbit from the innermost
    # nonzero radius encounters all the initial labels, in reverse order.
    start = ZH*1e-6
    state = (log(start), 1-K_INF+6*BETA*start**2/5, 1/3-2*BETA*start**4/35)
    # Neglected regular-centre terms are O(start^4), O(start^6).
    times = []
    samples = {}
    for j in range(192, -1, -1):
        z = ZH*10**(-j/32)
        target = log(z)
        if j != 192:
            count = 0
            while True:
                trial = advance(state, step)
                if trial[0] >= target:
                    break
                state = trial
                count += 1
            lo, hi = 0.0, step
            for _ in range(44):
                mid = (lo+hi)/2
                if advance(state, mid)[0] < target:
                    lo = mid
                else:
                    hi = mid
            state = advance(state, hi)
            times.append(step*count+hi)
        y, Q, U = state
        assert abs(y-target) < 1e-14 and 0 < U <= 1/3+1e-14
        samples[j] = z, fsum(times), U*z**3
    # Endpoint independently satisfies A=0 and W=1.
    assert abs(1-ZH**2*Q) < 1e-10
    _, end, volume = samples[0]
    return [(z, end-time, v/volume) for j in range(193)
            for z, time, v in [samples[j]]]


def main():
    coarse, fine = trajectory(1/512), trajectory(1/1024)
    with TABLE.open(encoding="utf-8", newline="") as stream:
        records = list(csv.reader(stream))
    assert records.pop(0) == ["log10_ratio", "z0", "time", "volume_fraction"]
    assert len(records) == 193
    time_errors, volume_errors = [], []
    for j, (row, (_, tc, vc), (z, t, v)) in enumerate(zip(records, coarse, fine)):
        label, z0, time, fraction = map(float, row)
        assert label == j/32 and isclose(z, z0, rel_tol=1e-12), (j, row)
        assert abs(tc-t) < 1e-10 and abs(vc/v-1) < 1e-10, (j, tc, t, vc, v)
        # Relative tolerance matters for volume fractions near 10^-18.
        assert abs(time-t) < 1e-10 and abs(fraction/v-1) < 1e-10, (j, row, t, v)
        if j:
            assert t > fine[j-1][1] and v < fine[j-1][2]
        else:
            assert time == 0 and fraction == 1
        time_errors.append(abs(time-t))
        volume_errors.append(abs(fraction/v-1))
        if j % 32 == 0:
            print(f"log10 ratio={j//32}, time={t:.12f}, V/Vh={v:.12g}")
    print(f"193 rows: max absolute time error {max(time_errors):.3g}, "
          f"max relative volume error {max(volume_errors):.3g}")


if __name__ == "__main__":
    main()
