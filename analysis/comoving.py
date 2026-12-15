"""Conservative communication times after two comoving observations.
The certificate uses only dimensionless bounds at or after the final readout.
"""
import csv
from math import expm1, hypot
from pathlib import Path

FILE=Path(__file__).resolve().parents[1]/'data/comoving.csv'
MAX_H=1.00001
MIN_Z=.8
MID=21/64
WIDTH=39/64
SIN=.207


def rows():
    for i in range(1,121):
        dt=i/40
        light=-MIN_Z*expm1(-MAX_H*dt)/MAX_H
        for j in (0,1,2,3,4):
            angle=j/8
            length=hypot(WIDTH,angle*SIN)
            k=length*MAX_H/MIN_Z
            passive=2*k/(-expm1(-2*MAX_H*dt)+k*k) if length<light else None
            yield dict(t=dt,angle=angle,reach=light,mid=MID,span=length,
                       required=length/light,passive=passive,margin=.9*light-length)


if __name__=='__main__':
    table=list(rows())
    with FILE.open('w',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=list(table[0]),lineterminator='\n')
        writer.writeheader()
        writer.writerows(table)
