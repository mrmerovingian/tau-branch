"""Независимые проверки спектра, причинного окна и различимости."""
import csv
from math import cos, exp, fsum, isclose, log, pi, sin, sqrt
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/"analysis"))
from coherent import MASS, quad, slope
from late_probe import U, D, moments


def spectral():
    # Прямое преобразование нечётной функции включения F′ на полупрямой.
    grid = [(z,2*w*slope(z)) for z,w in quad(0,1,512)]
    spectrum = []
    for q,w in quad(0,640,10240):
        h = fsum(a*sin(q*z) for z,a in grid)
        spectrum.append((q,w*h*h))
    return [fsum(w*q**j for q,w in spectrum) for j in range(5)]


def check():
    assert 1.602069 < 2*U-D and U+D < 1-D
    # Наклонные входящие волны на большем шаре приходят только после V_c.
    assert U + 0.95*U - 0.06 > 1.602069 and U+0.06 < 1
    with (ROOT/"data/late-probe.csv").open() as file:
        rows = [{k:float(v) for k,v in row.items()} for row in csv.DictReader(file)]
    assert len(rows) == 16
    m = moments(1024)
    s = rows[-1]
    for key in ("I","K","K3","J3","J5","S","M","L"):
        assert isclose(m[key], s[key], rel_tol=2e-7), key
    spec = spectral()
    for x, y in zip(spec, (pi*s["I"],s["J3"],pi*s["K"],s["J5"],pi*s["K3"])):
        assert isclose(x,y,rel_tol=2e-7), (x,y)
    # Интегрирование модуля плосковолнового коэффициента по направлениям.
    for key,j in (("M",0),("S",1),("L",2)):
        angular = fsum(w*(spec[j]+((1-z)*U/D)**2*spec[j+2])
                       for z,w in quad(-1,1,16))
        assert isclose(s[key], D**(1-j)*angular/(8*pi), rel_tol=2e-7)
    for row in rows:
        energy,g,mu = (row[k] for k in ("energy","gamma","mu"))
        assert isclose(3*energy,MASS*row["budget"])
        assert isclose(row["zeta"]**2*row["I"]/D,energy)
        assert isclose(g*g*row["L"],energy)
        assert isclose(row["zeta"]*row["I"],mu)
        phase = 2*g*mu
        lower = (1-2*g*g*row["second_bound"])*sin(phase)
        assert isclose(row["TV_min"],lower)
        assert isclose(row["info_min"],lower**2/(2*log(2)))
        assert abs(row["P_min"]-(1+lower)/2)<1e-12
        assert 0 <= row["TV_min"] <= row["TV_vac"]
        assert (lower>0) == (energy>0)
        # Прямой отклик спина на обе метки в гауссовом фоне.
        zgrid = quad(-10,10,512)
        avg = [fsum(w*exp(-z*z/2)*sin(2*g*(sqrt(row["S"])*z+b*mu))
                    for z,w in zgrid)/sqrt(2*pi) for b in (-1,1)]
        assert abs((avg[1]-avg[0])/2-row["TV_vac"]) < 1e-14
        assert abs(row["P_vac"]-(1+row["TV_vac"])/2) < 1e-12
    # Равновесная смесь двух сдвигов может обнулить ответ при фиксированном g.
    g = s["gamma"]
    assert abs(cos(2*g*(pi/(4*g)))) < 1e-14
    # Две смещённые решётки отличаются только в двух крайних точках.
    for n in (1,10,100):
        left,right = [set(range(-n+b,n+b+1,2)) for b in (-1,1)]
        assert len(left ^ right)==2 and len(left)==len(right)==n+1
    print("OK — окно, спектр, угловые моды, энергетический предел и две метки")


if __name__ == "__main__":
    check()
