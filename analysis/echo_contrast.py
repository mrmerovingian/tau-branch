"""Method envelopes and sharp conditional bounds on two nonnegative transfer functions."""
import csv
from fractions import Fraction
from itertools import product
from pathlib import Path

ROOT=Path(__file__).resolve().parents[1]/'data'
METHODS=('raw','adc','jav')


def load():
    pairs={}
    with (ROOT/'echo-sample-lag.csv').open() as f:
        for row in csv.DictReader(f):
            pairs.setdefault(row['id'],{})[row['band']]=row
    return pairs


def envelope(a,b):
    def compare(i,j):
        first,last=int(a[i]),int(b[j])
        up,down=int(a[i+'_plus']),int(b[j+'_minus'])
        assert up+down>0
        return last-down-first-up, Fraction(last-first,up+down)
    common=min(compare(i,i)[0] for i in METHODS)
    independent=min(compare(i,j)[0] for i,j in product(METHODS,repeat=2))
    threshold=min(compare(i,j)[1] for i,j in product(METHODS,repeat=2))
    x=max(int(a[i])+int(a[i+'_plus']) for i in METHODS)
    y=min(int(b[j])-int(b[j+'_minus']) for j in METHODS)
    assert y-x==independent
    return common,independent,threshold,x,y


def records():
    for tid,d in load().items():
        if len(d)<2 or not all(row[k] for row in d.values() for k in METHODS):
            continue
        x,y,q,a,b=envelope(d['W1'],d['W2'])
        rev=envelope(d['W2'],d['W1'])[1]
        yield tid,x,y,rev,q.numerator,q.denominator,a,b


if __name__=='__main__':
    rows=list(records())
    with (ROOT/'echo-contrast.csv').open('w',newline='') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow('id matched gap reverse num den upper1 lower2'.split())
        w.writerows(rows)
    print(len(rows),[r for r in rows if r[2]>0])
