"""Robust witnesses with a distinct line in each observing cycle and variable EVPA."""
import csv
from fractions import Fraction
from math import isqrt
from stokes import K, ROOT, read
from stokes_outliers import search


def cases():
    points=read()
    for angle in [0,1,2,5]:
        adjusted=[]
        for p in points:
            # An angle error of alpha in EVPA rotates (q,u) through 2 alpha.
            # Use sin x <= x, pi < 22/7 and round the radius upwards.
            norm=isqrt(p.x*p.x+p.y*p.y)+1
            extra=(44*angle*norm+1259)//1260
            adjusted.append(p._replace(sig=K//20+extra))
        for cycle in range(1,11):
            pts=[p for p in adjusted if p.cycle==cycle]
            for triple in search(pts,Fraction(1),'scaled'):
                yield (angle,cycle,*triple)


if __name__=='__main__':
    data=list(cases())
    with (ROOT/'data/stokes-rotation.csv').open('w',newline='') as stream:
        w=csv.writer(stream,lineterminator='\n')
        w.writerow(['angle','cycle','a','b','c'])
        w.writerows(data)
    print(len(data),'triples')
