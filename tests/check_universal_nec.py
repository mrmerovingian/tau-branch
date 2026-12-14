"""Проверка покрытия, знаков производных и последовательности с тремя корнями."""
import csv
from fractions import Fraction as Q
from math import asin, fsum, sqrt
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/"analysis"))
from universal_nec import critical, minimum, nec_cube, records


def check_boxes():
    with (ROOT/"data/universal-nec.csv").open() as src:
        rows = list(csv.DictReader(src))
    assert rows==[{k:str(v) for k,v in row.items()} for row in records()]
    assert len(rows)==37
    area,boxes = Q(0),[]
    for row in rows:
        a,b,c,d = (Q(row[k]) for k in ("q0","q1","s0","s1"))
        assert 0<=a<b<=1 and Q(3,4)<=c<d<=1
        for x,y,z,w in boxes:
            assert b<=x or y<=a or d<=z or w<=c
        area += (b-a)*(d-c)
        boxes.append((a,b,c,d))
        if row["method"]=="empty":
            assert c>=minimum(b) or d**3<nec_cube(b)
        elif row["method"]=="monotone":
            assert a>=Q(15,16) and d<=Q(13,16)
        else:
            assert row["method"]=="jensen" and Q(row["gap_lower"])>Q(1,25)
            # Альтернативная квадратура. Максимум Q на каждом отрезке достигается на конце.
            x = float(b)**3
            n = 2048
            coeff = 3*(1+2*x)
            def poly(t):
                return (2*x+4*(1+x)*t**3-t**6)/coeff-float(c)*t*t
            vals = [poly(i/n) for i in range(n+1)]
            j = fsum(1/sqrt(max(x,y)) for x,y in zip(vals,vals[1:]))/n
            m = float(minimum(a))
            rhs = 2*asin(sqrt(float(d)/m if d<m else 1))/sqrt(float(c))
            assert sqrt(max(float(c),m))*(j-rhs)>.04
    assert area==Q(1,4)


def check_corner():
    q,s = Q(15,16),Q(13,16)
    m = minimum(q)
    assert m>Q(".999") and s/m<Q(".814")
    assert 2*(1-q**3)**2/(1+2*q**3)**2<Q(".01")
    assert 2*q**3/(3*(1+2*q**3))>Q(".2") and 2*q*q/9>Q(".19")
    assert Q(".2")-s*Q(".4")**2>Q(1,40)
    assert (m-s)*Q(".4")**2>Q(1,40)
    assert Q(".431")**2<1-Q(".814")
    assert 1/(Q(".431")*Q("1.431"))-Q(1,6)<Q("1.5")
    assert Q(9,2)**3/36>Q("1.59")**2
    assert Q(".19")**2*Q(9,14)**2*Q(9,2)**3/4>Q(".58")**2
    assert m*Q("1.59")-Q("1.5")/m>0
    assert Q(".01")*(7/(2*m)+Q("1.5")*s/m**2)-Q(".58")*m<0


def direct_gap(q):
    # Прямое решение исходного уравнения V(A)=1, A_p=1.
    x = q**3
    m = q*(2+x)/(1+2*x)
    peak = (1+1/m)/2
    C = peak/(3*(1+2*x))
    k,lam = 4*C*(1+x),2*C*x
    def potential(r):
        return k/r-C/r**4+lam*r*r
    b = (2*C/k)**(1/3)
    h = potential(b)
    assert 0<h<potential(1/q)<1<potential(1)
    left,right = b,1.
    for _ in range(48):
        mid = (left+right)/2
        if potential(mid)>1:
            right = mid
        else:
            left = mid
    step = 1/(2048*right)
    def term(i):
        y = i*step
        return (1 if i in (0,2048) else 4 if i%2 else 2)/sqrt(lam-h*y*y+k*y**3-C*y**6)
    return step*fsum(term(i) for i in range(2049))/3-2*asin(sqrt(h))/sqrt(h)


def check():
    check_boxes()
    check_corner()
    lo,hi = critical()
    assert Q(".038992636")<lo<hi<Q(".038992639")
    gaps = [direct_gap(q) for q in (.9,.95,.99,.999,.9999)]
    assert all(x>y>hi for x,y in zip(gaps,gaps[1:]))
    assert gaps[-1]-float(lo)<.001
    print("OK — 37 ячеек, знаки производных, инфимум и три простых горизонта")


if __name__=="__main__":
    check()
