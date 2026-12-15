"""Conditional minimax readout for a finite exterior window."""
import csv
from math import erf,sqrt
from pathlib import Path


def plus(x,m,sigma):
    a=m+sigma*sigma/m
    z=min(1,abs(x)/a)
    return (1+(1 if x>=0 else -1)*z*(2-z))/2


if __name__=='__main__':
    with (Path(__file__).resolve().parents[1]/'data/outer-read.csv').open('w',newline='') as out:
        w=csv.writer(out,lineterminator='\n')
        w.writerow(['r','sigma_A','robust','normal','a_m'])
        for j in range(121):
            r=j/60
            w.writerow([r,r*.00042,(1+1/(1+r*r))/2,(1+erf(1/r/sqrt(2)))/2 if j else 1,1+r*r])
