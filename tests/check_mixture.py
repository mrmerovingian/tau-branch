"""Exact, standalone bounds for a two-template fit to all five flux bands."""
from fractions import Fraction as F
from itertools import product
from pathlib import Path
from math import lcm
import csv

DATA=Path(__file__).resolve().parents[1]/'data'


def table(name):
    with (DATA/(name+'.csv')).open() as f:
        return list(csv.DictReader(f))


def determinant(A):
    a,b,c,d,e,f,g,h,i=A
    return a*(e*i-f*h)+b*(f*g-d*i)+c*(d*h-e*g)


def nonsingular(A,err):
    # A multiaffine determinant lies in the convex hull of the vertex values.
    scale=lcm(*(x.denominator for x in A))
    corners=[(int(a*scale)*(err.denominator-err.numerator),
              int(a*scale)*(err.denominator+err.numerator)) for a in A]
    s=1 if determinant(A)>0 else -1
    assert all(s*determinant(v)>0 for v in product(*corners))


def no_orientation(rows,err):
    # At rank <= 2 one column is a nonnegative combination of the other two.
    # Eliminate its overall coefficient and intersect half-intervals for the weight.
    ratio=((1+err)/(1-err))**2
    for k in range(3):
        i,j=(b for b in range(3) if b!=k)
        u,v=F(0),F(1)
        xy=[(r[i]/r[k],r[j]/r[k]) for r in rows]
        for (a,b),(c,d) in product(xy,repeat=2):
            base=a-ratio*c
            slope=(b-ratio*d)-base
            if slope>0:
                v=min(v,-base/slope)
            elif slope<0:
                u=max(u,-base/slope)
            elif base>0:
                u=2
                break
        assert u>v


flux=table('stokes-flux')
terms=table('mixture')
assert len(terms)==485
for key,n,ids,bands,lower,upper in [
        ('all',298,(0,2,143,237,254,361),(1,2,5),'2.5241370682','2.5241370683'),
        ('slit',159,(129,287,365),(1,2,4),'1.9367223927','1.9367223928'),
        ('march',13,(55,59,66),(1,2,3),'0.3072787872','0.309761')]:
    ref={int(r['idx']):r for r in flux if key=='all' or
         (key=='slit' and int(r['cycle'])>=3 and r['aperture']=='5' and F(r['airmass'])<=F('1.5')) or
         (key=='march' and r['date'].startswith('2010-03-'))}
    assert len(ref)==n
    value=lambda i,b:F(ref[i]['I'+str(b)])
    no_orientation([[value(i,b) for b in bands] for i in ids],F(lower)/100)
    if len(ids)==3:
        nonsingular([value(i,b) for i in ids for b in bands],F(lower)/100)
    def factors(kind):
        return {int(r['idx']):(F(r['first']),F(r['second'])) for r in terms
                if r['sample']==key and r['kind']==kind}
    S,W=factors('band'),factors('epoch')
    assert set(S)==set(range(1,6)) and set(W)==set(ref)
    assert all(min(x)>=0 for x in [*S.values(),*W.values()])
    errors=[]
    for i,(a,b) in W.items():
        for j,(x,y) in S.items():
            errors.append(abs((a*x+b*y)/value(i,j)-1))
    assert F(lower)<100*max(errors)<F(upper)
    print(key,len(errors),'entries, all orientations excluded at lower bound, certified open interval (%)',lower,upper)
