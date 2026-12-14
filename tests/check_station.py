"""Рациональные границы входа и независимые проверки условий Израэля."""
import csv
from math import fsum, isclose, pi, sqrt
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/"analysis"))
from certify_branch import C, K, L, Q, f, quadrature
from station import DELTA, FS, RESIDUAL, RS, T, emission, station, trace


def certify():
    left = quadrature(Q("2.07"),16384)
    right = quadrature(Q("2.072"),16384)
    assert Q(".949437") < left[0] < left[1] < Q(".949532")
    assert Q(".950402") < right[0] < right[1] < Q(".950498")
    y = 9*L*Q("1.32")**2/4
    assert 1+(K+2*L)*y*(1+y/6)**2/L > Q("9.034") > Q("2.072")**3

    lo, hi = Q("2.154461700"), Q("2.154461702")
    a, b = Q("2.067"), Q("2.15447")
    delta, reserve = Q("1e-12"), Q("1e-5")
    assert (DELTA,RESIDUAL,T) == (float(delta),float(reserve),.001)
    # Числитель f' как функция R³ строго убывает на [a,b].
    def sign(r):
        return K*r**3 - 4*C - 2*L*r**6
    assert K < 4*L*a**3 and sign(lo)>0>sign(hi)
    assert a<lo<hi<b
    fs_low, fs_high = Q(".00047886"), Q(".00047887")
    assert fs_low < 1-K/lo+C/hi**4-L*hi**2
    assert fs_high > 1-K/hi+C/lo**4-L*lo**2
    c2 = Q(".00046957")
    assert fs_low-2*(reserve+delta)/lo > c2
    assert (fs_high/c2-1)/4 < Q(".00496")
    assert 15*hi*delta/(16*c2*reserve) < Q(".000431")
    assert delta/(Q("3.2")*fs_high**2) > Q(".0000013627")

    # Вогнутость Rf, граница |F_R| и барьер для W по неравенству exp(x)≤1/(1−x).
    assert L*a**6 > 2*C
    assert (min(a*f(a),b*f(b))-2*delta)/b > Q(".000171")
    assert (K+2*delta)/a**2 + 4*C/a**5 + 2*L*b < 1
    width = Q(".0011")
    assert 1-fs_high > Q(".999")**2
    assert Q("1.999")*(1-width/2) > Q("1.99")
    assert 2/(1-width/2) < Q("2.01")
    assert width*Q("1.2")*Q("2.201") < Q(".003")


def junction():
    # Проверка по скачкам обеих компонент внешней кривизны.
    assert abs(float(K)/RS**2-4*float(C)/RS**5-2*float(L)*RS)<1e-14
    for delta in (0.,1e-13,DELTA):
        for j in range(-1,202):
            v = T*j/200
            row = station(v,delta)
            b,c = sqrt(row["F_in"]),sqrt(row["F_out"])
            rate = row["dm_dv"]
            dk_ang = (c-b)/RS
            dk_time = (row["M_out"]/c-row["m"]/b)/RS**2-rate/(RS*b**3)
            assert isclose(-dk_ang/(4*pi),row["sigma"],rel_tol=1e-11)
            assert abs((dk_ang+dk_time)/(8*pi)-row["pressure"])<1e-17
            assert abs(row["pressure"]) <= row["sigma"]
            assert 0<=rate<=1.875*delta/T+1e-23
    # Вне импульса обе статические станции удовлетворяют тем же связям.
    assert emission(-T,DELTA)==(0.,0.) and emission(2*T,DELTA)==(DELTA,0.)


def numerical():
    with (ROOT/"data/station.csv").open() as file:
        table = [{k:float(v) for k,v in row.items()} for row in csv.DictReader(file)]
    assert len(table)==99
    for delta in (0.,DELTA/10,DELTA):
        stored = [r for r in table if r["delta_M"]==delta]
        fine = trace(delta,2048)
        assert len(fine)==len(stored)==33
        for r,s in zip(fine,stored):
            for key,val in r.items():
                assert isclose(val,s[key],rel_tol=2e-10), (key,val,s[key])
            assert r["F"]>.000171 and -1.01<r["U"]<0
            assert abs(r["Gamma"]+r["Gamma_loss"]-1)<1e-14
            assert abs(r["Gamma"]**2-r["U"]**2-r["F"])<1e-14
            assert abs(r["W"]-r["Gamma"]+r["U"])<1e-14
        assert 2.07<fine[0]["R"]<2.072 and -1.32<fine[0]["t"]<0
        assert .0417<fine[0]["delay"]<.0418
        end = fine[-1]
        assert isclose(end["E_local"],2*delta/(sqrt(FS)+sqrt(FS-2*delta/RS)))
        # Интегрирование по локальным часам принимает во внимание красное смещение.
        def simpson(fn):
            weights = [1]+[4,2]*15+[4,1]
            return T/96*fsum(w*fn(r) for w,r in zip(weights,fine))
        local = simpson(lambda r:r["dm_dv"]/sqrt(r["F_in"]))
        dust = simpson(lambda r:4*pi*r["R"]**2*r["flux_dust"]*r["W"])
        assert isclose(local,end["E_local"],rel_tol=5e-6)
        assert isclose(dust,end["E_dust"],rel_tol=5e-6)
        if delta:
            assert .5<end["E_dust"]/delta<.5001
            assert .241<end["Gamma_loss"]/delta<.242
        else:
            assert end["E_dust"]==end["Gamma_loss"]==0


if __name__=="__main__":
    certify()
    junction()
    numerical()
    print("OK — первый луч, статическая область, давление станции, энергия и сходимость")
