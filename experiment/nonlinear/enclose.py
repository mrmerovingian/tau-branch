"""Rational bounds for the first loss of strict trapping along u=1.
The proof of the uniform bootstrap is in the accompanying text.
This is an analytic enclosure using certified ray inputs, not interval PDE integration.
"""
import csv
from fractions import Fraction as Q
import hashlib
import io
from pathlib import Path
import sys

HERE=Path(__file__).resolve().parent
SOURCE=HERE.parent/'stability'/'certificates.csv'
SCALE=10**40

def require(ok,what):
    if not ok:
        raise ValueError(what)

def decimal(z,upper):
    n=(z*SCALE).__ceil__() if upper else (z*SCALE).__floor__()
    return f'{n//SCALE}.{n%SCALE:040d}'

def rows():
    require(hashlib.sha256(SOURCE.read_bytes()).hexdigest()=='e334962eedd57ee216b46148db125785dc8179e790a5a33e7cc427ea936eb930','source')
    spectral={r['case']:Q(r['crossing']) for r in csv.DictReader((HERE/'spectral.csv').read_text().splitlines())
              if r['degree']=='18' and r['crossing']}
    for r in csv.DictReader(SOURCE.read_text().splitlines()):
        name,n=r['case'],int(r['n'])
        low,high=Q(r['b_lo']),Q(r['b_hi'])
        nu=Q(1,2**(4*n))
        require(Q(104,100)<low<=high<Q(5,4),'b')
        require(n>=6 and Q(r['G_hi'])<=2 and Q(r['v_lo'])<=nu<=Q(r['v_hi']),'bootstrap inputs')
        # 2 b² nu /(b²-1) decreases with b. Bound loss of rho² up to twice the upper estimate.
        lo=2*high**2*nu/(high**2-1)
        base=2*low**2*nu/(low**2-1)
        T=2*base
        require(2*T<Q(1,1024),'strip')
        loss=3*(high*nu*T/4+254*T*T)
        require(low**2-1-loss>0,'positive derivative')
        hi=base/(1-loss/(low**2-1))
        require(hi<T,'closed bracket')
        # c>=1/2 implies v<=2T. Then 1-164T <= c <= 1/(1-164T).
        fac=1-164*T
        require(fac>0,'time scale')
        vl,vh=lo*fac,hi/fac
        measured=spectral.get(name) if n==6 else None
        if measured is not None:
            require(vl<measured<vh,'spectral value outside analytic bounds')
        yield [name,n,decimal(lo,False),decimal(hi,True),decimal(vl,False),decimal(vh,True),
               decimal(hi/lo-1,True),str(float(measured)) if measured is not None else '']

def main():
    table=list(rows())
    require(len(table)==66 and sum(bool(t[-1]) for t in table)==2,'coverage')
    out=io.StringIO()
    dest=HERE/'results'/'crossing.csv'
    wr=csv.writer(out,lineterminator='\n')
    wr.writerow(['case','n','affine_lo','affine_hi','v_lo','v_hi','relative_affine_width_hi','spectral_v'])
    wr.writerows(table)
    if sys.argv[1:]==['--write']:
        dest.write_bytes(out.getvalue().encode())
    else:
        require(sys.argv[1:]==[] and dest.read_bytes()==out.getvalue().encode(),'stored values')
    print('66 analytic enclosures, two spectral coordinates within brackets')
    print('largest relative width',max(t[-2] for t in table))
    for t in table:
        if t[-1]:print(t)

if __name__=='__main__':
    main()
