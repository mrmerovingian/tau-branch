"""Exact cutoff selection and roots in the boundary layer, N=2 in the example."""
from decimal import Decimal as D, localcontext
from pathlib import Path
import csv
import json

ROOT = Path(__file__).resolve().parents[1]


def compute(exponent, step):
    with localcontext() as ctx:
        ctx.prec = 50
        k = D(10)**(-exponent)
        t = D(step)/100
        beta = t-3+k
        eps = 3*k+beta*k*k
        def margin(x):
            # Direct Kottler function in y = r/N
            y = 1 + k*x
            return ((1-k) - 2/(3*y) - (1-eps)*y*y/3)/(k*k)
        cap = (1/(1-eps).sqrt()-1)/k
        center = ((1-eps)**(-D(1)/3)-1)/k
        out = dict(power=exponent, step=step, beta=float(beta), epsilon=float(eps),
                   center=float(center), cap=float(cap), open=step>0,
                   left=None, right=None, included=False, width=0.)
        if step <= 0:
            return out

        def root(a, b, rising):
            for _ in range(90):
                x = (a+b)/2
                if (margin(x)<0) == rising:
                    a=x
                else:
                    b=x
            return (a+b)/2
        assert margin(D(-1))<0<margin(center) and margin(D(4))<0
        lo,hi = root(D(-1),center,True),root(center,D(4),False)
        right = min(cap,hi)
        out.update(left=float(lo), right=float(right), included=hi<cap, width=float(right-lo))
        return out


def main():
    rows=[compute(p,i) for p in [2,3,4,5,6] for i in range(-100,401)]
    with (ROOT/'data/simultaneous.csv').open('w',encoding='utf8',newline='') as f:
        w=csv.DictWriter(f, fieldnames=list(rows[0]),lineterminator='\n')
        w.writeheader()
        w.writerows(rows)
    payload=json.dumps(rows,allow_nan=False,separators=(',',':'))
    (ROOT/'assets/simultaneous-data.js').write_text(
        'window.simultaneousData='+payload+';\n',encoding='utf8')
    print(len(rows),'rows,',sum(r['open'] for r in rows),'strictly feasible')


if __name__=='__main__':
    main()
