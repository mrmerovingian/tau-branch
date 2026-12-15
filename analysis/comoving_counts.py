"""Fixed detected sample counts for a two-mode energy readout.

The mode conversion and fixed sample count are additional assumptions.
Decimal arithmetic avoids cancellation for contrasts much smaller than 1e-8.
"""
import csv
from decimal import Decimal as D, ROUND_CEILING, localcontext
from pathlib import Path

DATA=Path(__file__).resolve().parents[1]/'data'
UPPER=D('1.324e-6')


def count(ratio):
    return int(ratio.to_integral_value(rounding=ROUND_CEILING))


def limits(lo,hi,bias,err):
    # Helstrom lower bound for n copies. Counting uses the classical
    # affinity. The paired rule discards equal labels in matched pairs.
    def quantum(z):
        return count((4*err*(1-err)).ln()/(1-z*z).ln())
    def classic(z):
        return count(2*(2*err).ln()/(1-z*z).ln())
    q=(1-bias*bias)/(2*(1+bias*hi))
    gap=q*lo*lo/(1+(1-lo*lo).sqrt())
    pairs=count((2*err).ln()/(1-gap).ln())
    return dict(lower=quantum(hi),optimal=quantum(lo),direct=classic(lo),pairs=pairs)


def rows():
    with (DATA/'comoving-finite.csv').open() as inp:
        finite=list(csv.DictReader(inp))
    with localcontext() as cx:
        cx.prec=90
        for i in (0,64,136):
            c=finite[i]
            for e in (D('.05'),D('.01'),D('.001')):
                for b in (D('0'),D('.2'),D('.8')):
                    for k in range(13):
                        amp=D(10)**(-k)
                        lo=D(c['contrast'])*amp
                        hi=UPPER*amp
                        yield dict(x=c['x'],err=e,bias=b,k=k,amp=amp,lo=lo,hi=hi,
                                   **limits(lo,hi,b,e))


if __name__=='__main__':
    result=list(rows())
    with (DATA/'comoving-counts.csv').open('w',newline='') as f:
        writer=csv.DictWriter(f,list(result[0]),lineterminator='\n')
        writer.writeheader()
        writer.writerows(result)
    print(len(result),'sample budgets')
    print(next(r for r in result if r['k']==0 and r['err']==D('.05') and
               r['bias']==D('.2') and r['x']=='0.90625000'))
