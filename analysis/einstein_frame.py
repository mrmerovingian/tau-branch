"""Einstein-frame focusing and two exact reconstructions of the empty FLRW core."""
import csv
from math import exp, tan
from pathlib import Path

if __package__:
    from . import focusing
else:
    import focusing


ROOT = Path(__file__).resolve().parents[1]
HEADER = 'eta r H xi R minus lambda s threshold cap F_zero F_regular Z_zero Z_regular'.split()


def solve(n=64000):
    ray = focusing.solve(n)
    T = ray[-1][0]+focusing.ELL
    ti, ri, Hi, xi, Ri, ki = ray[0][:6]
    k, kappa = Hi/ri, ri/(T-ti)
    result = []
    for t,r,H,x,R,minus,plus,p,lam,*_ in ray:
        s = 1/tan(x)-1/tan(xi)
        cap = (Ri/(R*(1-Ri*ki*s)))**2
        f0 = ((r/ri)*exp(k*(t-ti)))**2
        f1 = (r/(kappa*(T-t)))**2
        z0 = f0*(1-3*(k-H/r)**2/(1+k*k))
        z1 = f1*(1-3*(1/(T-t)-H/r)**2)
        result.append((t,r,H,x,R,minus,lam,s,-2*p,cap,f0,f1,z0,z1))
    return result


if __name__ == '__main__':
    rows = solve()
    with (ROOT/'data'/'einstein-frame.csv').open('w', newline='') as stream:
        table = csv.writer(stream, lineterminator='\n')
        table.writerow(HEADER)
        table.writerows(rows)
    print(len(rows),'samples')
    for i in (0,140,430,-1):
        print(dict(zip(HEADER, rows[i])))
