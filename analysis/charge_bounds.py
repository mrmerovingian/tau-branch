"""Outward interval enclosure of characteristic fields for the charged collar.

All endpoints are integers in units 1/S. No floating point in the proof.
"""
from math import isqrt
from fractions import Fraction
from pathlib import Path
import csv

S=10**15
ROOT=Path(__file__).resolve().parents[1]


class I:
    __slots__=('lo','hi')
    def __init__(self,lo,hi=None):
        self.lo=lo
        self.hi=lo if hi is None else hi
        assert self.lo<=self.hi

    def __neg__(self):
        return I(-self.hi,-self.lo)

    def __add__(self,b):
        if isinstance(b,int):return I(self.lo+S*b,self.hi+S*b)
        return I(self.lo+b.lo,self.hi+b.hi)
    __radd__=__add__

    def __sub__(self,b):return self+(-b)
    def __rsub__(self,b):return -self+b

    def __mul__(self,b):
        if isinstance(b,int):
            if b<0:return -self*(-b)
            return I(self.lo*b,self.hi*b)
        v=(self.lo*b.lo,self.hi*b.lo,self.lo*b.hi,self.hi*b.hi)
        return I(min(v)//S,-(-max(v)//S))
    __rmul__=__mul__

    def __truediv__(self,b):
        if isinstance(b,int):
            assert b>0
            return I(self.lo//b,-(-self.hi//b))
        return self*b.inverse()

    def __rtruediv__(self,b):return self.inverse()*b

    def inverse(self):
        assert self.lo>0
        return I((S*S)//self.hi,-((-S*S)//self.lo))

    def sqrt(self):
        assert self.lo>=0
        return I(isqrt(S*self.lo),isqrt(S*self.hi)+1)

    def exp(self):
        # e^x, |x|<3. Taylor through degree 10 for x/64 with |remainder|<1/S.
        assert max(abs(self.lo),abs(self.hi))<3*S
        def endpoint(a,upper):
            v=I(a)/64
            y=I(S)
            for j in range(10,0,-1):y=1+v*y/j
            y=y+I(-1,1)
            for _ in range(6):y=y*y
            return y.hi if upper else y.lo
        return I(endpoint(self.lo,False),endpoint(self.hi,True))

    def absmax(self):return max(abs(self.lo),abs(self.hi))

    def __repr__(self):return f'[{self.lo/S:.7g},{self.hi/S:.7g}]'


def box(l,h=None):
    a=Fraction(str(l))*S
    b=a if h is None else Fraction(str(h))*S
    return I(a.numerator//a.denominator,-(-b.numerator//b.denominator))


def initial(r2,q2,alpha,b=None):
    # w, D±w, s, D±s, Phi1, Phi2, sqrt(w) D±Phi1, sqrt(w) D±Phi2
    if b is None:b=box('-.5')
    P=(2*(box('1.0004')+box('.04')*b-3*r2-q2)).sqrt()
    second=alpha*P
    return (box(1),box('.04'),box(0),b,box(0),box(0),
            I(((1-alpha*alpha/2)*P).lo,P.hi),I(-second.hi,second.hi))


def rates(z,r2,q2):
    w,g,s,h,f,b,a,j=z
    x=w.sqrt()
    e=(s*2).exp()
    u=1/w
    potential=r2*(3+f*f+b*b)
    # W = potential * w + q^2/w. Bounds are shared between the two signs.
    W=w*potential+q2*u
    C=(e+g*g*u/4)*u
    m=2*r2*e*x
    out=(g,2*e*(W-1),h,C-(a*a+j*j)*u/2-2*e*q2*u*u,
         a/x,j/x,-g*a*u/2-m*f,-g*j*u/2-m*b)
    return out,e*(potential+q2*u*u-2*r2)-C


def tube(z,r2,q2,n):
    # The padded box must strictly contain the images of all partial steps.
    ds,_=rates(z,r2,q2)
    for factor in (2,4,8):
        slab=[]
        for x,d in zip(z,ds):
            margin=(d.absmax()+S//1000)*factor//n+2
            slab.append(I(x.lo-margin,x.hi+margin))
        ds,Q= rates(slab,r2,q2)
        if all(b.lo<x.lo+min(d.lo,0)//n and
               b.hi>x.hi-(-max(d.hi,0)//n) for b,x,d in zip(slab,z,ds)):
            return tuple(x+d/n for x,d in zip(z,ds)),slab,Q
    raise AssertionError('Tube failed')


def metrics(z):
    w,g,s,h,f,b,a,j=z
    assert g.hi<0
    scale=2*w.sqrt()/(-g)
    return dict(w=w,gradient=-g,Xr=g*g/((2*s).exp()*4*w),
                phi=(f*f+I(0,b.absmax())*I(0,b.absmax())).sqrt(),
                minusP1=scale*a,absP=scale*(a*a+I(0,j.absmax())*I(0,j.absmax())).sqrt())


def checked(n=2000,write=True):
    assert n%100==0
    r2=box(0,'.000004')
    q2=box(0,'.0001')
    z=initial(r2,q2,box('.35'))
    tau=box(0)
    rows=[]
    for i in range(1,n*9//10+1):
        z,slab,Q=tube(z,r2,q2,n)
        tau=tau+slab[2].exp()/n
        assert slab[0].lo>0
        if i<=n*28//100:
            assert Q.absmax()<box('1.002').lo
            assert slab[0].hi<box('1.0201').lo
        if i==n//20:
            assert z[1].hi<box('-.057').lo
        if i>n//20:
            assert slab[1].hi<0
        if i==n//4:assert tau.hi<box('.236').lo
        if i==n*28//100:assert tau.lo>box('.260').hi
        if i%(n//100)==0:
            w,g,s,h,f,b,a,j=z
            M=dict(w=w,g=g,s=s,tau=tau,Xr=g*g/((2*s).exp()*4*w))
            if i>=n//20:M.update(metrics(z))
            record={'t':i/n}
            for key in ('w','g','s','tau','Xr','phi','minusP1','absP'):
                for attr in ('lo','hi'):
                    record[key+'_'+attr]=getattr(M[key],attr)/S if key in M else ''
            rows.append(record)
    m=metrics(z)
    for key,low,high in [('w','.41','.45'),('gradient','1.06','1.18'),
                         ('Xr','1.54','3.21'),('minusP1','2.16','3'),
                         ('phi','0','1.8'),('absP','0','2.90')]:
        assert m[key].lo>box(low).hi and m[key].hi<box(high).lo
    assert tau.hi<box('.733').lo
    # Duhamel bound for the second field and the physical-clock window
    F=Fraction
    assert F('1.4')**2 < F('1.9608')-6*F('.000004')-2*F('.0001')
    assert F('1.401')**2 > F('1.9608')
    assert 1-F(1,3)+F(1,18)-F(1,162)>F('.7')
    gain=F('1.002')*F('.28')**2/2
    signal=F('.01')*F('1.4')*F('.7')*(1-F('.35')**2/6)
    response=(signal-F('.02')*F('1.401')*gain/(1-gain))/F('1.01')
    assert response>F('.0083')
    if write:
        with (ROOT/'data/charge-bounds.csv').open('w',newline='') as out:
            c=csv.DictWriter(out,fieldnames=rows[0].keys(),lineterminator='\n')
            c.writeheader()
            c.writerows(rows)
    print(n,'steps per unit, alpha<=.35, q<=.01 at t=.90',m,'tau',tau,
          'positive response / alpha >=',float(response))
    return rows


def early_original():
    """Same geometry and scalar mass as version 0.19, with electric charge."""
    r2=box(0,'.000004')
    q2=box(0,'.0001')
    z=initial(r2,q2,box('.35'),box('.02'))
    tau=box(0)
    for i in range(1,1101):
        z,slab,Q=tube(z,r2,q2,2000)
        if i<=560:assert Q.absmax()<box('1.19').lo and slab[0].hi<box('1.0201').lo
        if i==100:assert z[1].hi<box('-.06').lo
        if i>100:assert slab[1].hi<0
        tau=tau+slab[2].exp()/2000
        if i==500:assert tau.hi<box('.252').lo
        if i==560:assert tau.lo>box('.280').hi
    m=metrics(z)
    assert box('.712').lo<m['w'].lo<m['w'].hi<box('.721').hi
    assert box('1.056').lo<m['gradient'].lo<m['gradient'].hi<box('1.105').hi
    N=1/m['Xr']
    assert N.hi<box('2.89').lo and (q2*N/m['w']).hi<box('.00041').lo
    assert m['phi'].hi<box('.92').lo and m['minusP1'].lo>box('2.39').hi
    assert m['absP'].hi<box('2.86').lo and tau.hi<box('.561').lo
    F=Fraction
    assert F('1.414')**2<F('2.0024')-6*F('.000004')-2*F('.0001')
    assert F('1.416')**2>F('2.0024')
    gain=F('1.19')*F('.28')**2/2
    response=(F('.01')*F('1.414')*F('.7')*(1-F('.35')**2/6)
              -F('.02')*F('1.416')*gain/(1-gain))/F('1.01')
    assert response>F('.0081')
    print('b=.02, alpha<=.35, q<=.01 at t=.55',tau,'response/alpha >=',float(response))


def band(n=2000,write=True):
    r2=box(0,'.000004')
    q2=box(0,'.0001')
    alpha=box('.35')
    slices=list(range(-50,-1,4))+[-1,0,1,2]
    records=[]
    F=Fraction
    for l,u in zip(slices,slices[1:]):
        b=box(F(l,100),F(u,100))
        z=initial(r2,q2,alpha,b)
        tau=box(0)
        for i in range(1,55*n//100+1):
            z,slab,Q=tube(z,r2,q2,n)
            if i<=n*28//100:
                assert Q.absmax()<box('1.22').lo and slab[0].hi<box('1.0201').lo
            if i>n//20:assert slab[1].hi<0
            tau=tau+slab[2].exp()/n
            if i==n//4:tstart=tau.hi
            if i==n*28//100:tend=tau.lo
        m=metrics(z)
        N=1/m['Xr']
        H=q2*N/m['w']
        U=m['minusP1']
        D=1+N+3*H-U*U/2-box('.47')*U
        assert m['w'].lo>box('.70').hi and m['w'].hi<box('.78').lo
        assert m['gradient'].lo>box('.78').hi and m['gradient'].hi<box('1.11').lo
        assert U.lo>box('2.30').hi and m['absP'].hi<4*S
        assert m['phi'].hi<box('.92').lo and N.hi<box('4.5').lo and H.hi<box('.0007').lo
        assert D.hi<box('-.04').lo and tau.hi<box('.561').lo
        assert tstart<box('.252').lo and tend>box('.260').hi
        row=dict(b0=l/100,b1=u/100,w_min=m['w'].lo/S,w_max=m['w'].hi/S,
                 g_min=m['gradient'].lo/S,g_max=m['gradient'].hi/S,
                 U_min=U.lo/S,P_max=m['absP'].hi/S,phi_max=m['phi'].hi/S,
                 N_max=N.hi/S,H_max=H.hi/S,D_max=D.hi/S,tau_max=tau.hi/S,
                 clock_min=tstart/S,clock_max=tend/S)
        records.append(row)
    gain=F('1.22')*F('.28')**2/2
    response=(F('.01')*F('1.4')*F('.7')*(1-F('.35')**2/6)
              -F('.02')*F('1.416')*gain/(1-gain))/F('1.01')
    assert response>F('.00809')
    if write:
        with (ROOT/'data/charge-band.csv').open('w',newline='') as out:
            c=csv.DictWriter(out,fieldnames=records[0].keys(),lineterminator='\n')
            c.writeheader()
            c.writerows(records)
    print('B band',len(records),{k:round((min if k.endswith('_min') else max)(r[k] for r in records),6) for k in records[0]})
    return records


if __name__=='__main__':
    checked()
    early_original()
    band()
