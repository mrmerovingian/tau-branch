"""Independent log differences and direct acceleration test for Gaia BH3."""

import csv
from decimal import Decimal as D, getcontext
from math import cos, erf, exp, hypot, isclose, pi, sin, sqrt
from pathlib import Path

getcontext().prec = 50
BH, STAR = D("31.11"), D(".81")
PC = D("3.0856775814913673e16")
YR = D("31557600")
H = D(".0674") * YR / PC


def ratios(log_scale, k, mode):
    growth = (k * log_scale).exp()
    mass = BH * growth
    total = (mass+STAR)/(BH+STAR)
    fraction = mass/(mass+STAR)
    reduced = fraction / (BH/(BH+STAR))
    size = {"J": 1/(reduced**2 * total), "h": 1/total,
            "fixed": total**(D(1)/3), "minimax": (total**3/growth**2)**D(".2")}[mode]
    phase_rate = (total/size**3).sqrt()
    j = reduced * size**2 * phase_rate
    if mode == "J":
        assert abs(j-1) < D('1e-45')
    return 1/phase_rate, size*reduced, size**2*phase_rate


def close(x, y):
    assert isclose(float(x), float(y), abs_tol=2e-23, rel_tol=3e-12), (x,y)


def check_table():
    path = Path(__file__).resolve().parents[1] / "data" / "orbit-coupling.csv"
    with path.open() as file:
        rows = list(csv.DictReader(file))
    keys = {(D(r['k']),r['mode']) for r in rows}
    assert len(keys) == len(rows) == 164
    assert keys == {(D(i)/10,m) for i in range(41) for m in ("h","J","minimax","fixed")}
    # Convert proper motion to transverse velocity before computing perspective acceleration.
    vt = 4.740470463533348 * hypot(28.317,155.221) / 1.715
    distance_km = float(PC)/1.715
    pp = 4399.63*86400
    shk = vt**2 / (299792.458 * distance_km) * float(YR) * pp
    drift = (357.31/distance_km) * float(YR) * 28.15e6
    for row in rows:
        k, mode = D(row["k"]), row["mode"]
        step = D('1e-7')
        plus = ratios(step,k,mode)
        minus = ratios(-step,k,mode)
        p, a, h = ((u/v).ln() * H/(2*step) for u,v in zip(plus,minus))
        close(row["period_rate"], p)
        close(row["axis_rate"], a)
        close(row["mass_rate"], 3*a-2*p)
        close(row["xi"], (ratios(step,D(1),mode)[2] /
                         ratios(-step,D(1),mode)[2]).ln()/(2*step))
        close(row["pdot_syr"], p*D(str(pp)))
        close(row["alpha_nasyr"], a*D("28.15e6"))
        close(row["shk_syr"],shk)
        close(row["perspective_nasyr"],drift)
        assert max(abs(a),abs(p)) >= abs(3*a-2*p)/5
        if mode == "minimax":
            close(a,-p)
        if mode == "fixed":
            assert abs(p) < D("1e-45")
        if mode == "h":
            assert abs(h) < D("1e-45")


def check_force():
    # Synthetic rapid growth for good numerical conditioning. Mean motion = 1.
    e, rate = .7393, .04
    x0 = 31.11/31.92
    def orbit(t):
        anomaly = t
        for _ in range(15):
            anomaly -= (anomaly-e*sin(anomaly)-t)/(1-e*cos(anomaly))
        total = (1-x0)+x0*exp(rate*t)
        scale = total**(1/3)
        return scale*(cos(anomaly)-e), scale*sqrt(1-e*e)*sin(anomaly)
    dt = .0004
    for j in range(32):
        t = j*pi/16
        total = (1-x0)+x0*exp(rate*t)
        x = x0*exp(rate*t)/total
        radius = hypot(*orbit(t))
        for a,b,c,d,f in zip(*(orbit(t+i*dt) for i in range(-2,3))):
            speed = (a-8*b+8*d-f)/(12*dt)
            accel = (-a+16*b-30*c+16*d-f)/(12*dt**2)
            rhs = (-total*c/radius**3 + (2*rate*x/3)*speed
                   + rate**2*x*(3-4*x)*c/9)
            assert abs(accel-rhs) < 5e-7, (j,accel,rhs)


def check_spans():
    data = Path(__file__).resolve().parents[1] / "data"
    with (data / "orbit-coupling.csv").open() as f:
        rates = {(r["k"],r["mode"]): r for r in csv.DictReader(f)}
    with (data / "orbit-coupling-span.csv").open() as f:
        rows = list(csv.DictReader(f))
    assert len(rows) == 328
    assert {(r["k"],r["mode"],int(r["years"])) for r in rows} == {
        (k,mode,t) for k,mode in rates for t in (10,30)}
    e, alpha = .7393, 28.15e6
    # True vector norms and velocity per unit mean anomaly over one ellipse.
    angles = [2*pi*i/512 for i in range(512)]
    radii = [hypot(cos(u)-e,sqrt(1-e*e)*sin(u)) for u in angles]
    speeds = [hypot(sin(u),sqrt(1-e*e)*cos(u))/(1-e*cos(u)) for u in angles]
    for row in rows:
        r = rates[row["k"],row["mode"]]
        t = int(row["years"])
        raw = [-float(r["period_rate"])*float(YR)*(t*i/4)**2/2 for i in range(-2,3)]
        # The second difference annihilates all affine trends.
        peak = abs(raw[0]-2*raw[2]+raw[4])/4
        close(row["peak_s"],peak)
        # Boole's rule integrates squared residuals of a quadratic exactly.
        weights = (7,32,12,32,7)
        mean = sum(w*v for w,v in zip(weights,raw))/90
        rms = sqrt(sum(w*(v-mean)**2 for w,v in zip(weights,raw))/90)
        close(row["rms_s"],rms)
        phase = alpha * max(speeds) * (2*pi*peak/(4399.63*86400))
        size = max(radii) * alpha * abs(float(r['axis_rate'])) * t/2
        close(row["phase_nas"],phase)
        close(row["size_nas"],size)
        close(row["bound_nas"],phase+size)
        noise = float(row["noise95_nas"])
        if phase+size:
            close(erf((phase+size)/(2*sqrt(2)*noise)),.90)
        else:
            assert noise == 0
    eps = 4*float(H)*15
    assert eps < 4.2e-9 and 5*eps**2*15*float(YR) < 4.2e-8
    assert alpha*(max(radii)*eps**2 + max(speeds)*2*pi*4.2e-8/(4399.63*86400)) < 6e-8


if __name__ == '__main__':
    check_table()
    check_force()
    check_spans()
    print("164 secular forecasts, 32 acceleration tests and 328 post-fit bounds OK")
