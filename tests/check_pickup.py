"""Independent rational check of the finite response box and surviving record.

Uses the lower solution of the inhomogeneous wave equation in notes/pickup.md.
The step values are bracketed independently of the generator by the
fixed-point Horner scheme used in check_walldata.
"""
import csv
from pathlib import Path
from fractions import Fraction as F
from check_walldata import step,M
from check_parent_bounds import sin
from check_writer_strip import diamond

DATA=Path(__file__).resolve().parents[1]/'data'
h=F(1,4096)
ell=8*h
L=F('.999')
px,dx=F('2e-5'),F('2e-11')


def box():
    assert sum(diamond())<F('.297')
    assert (1-2*F('.297'))/(1-F('.297'))/4>F('.14')
    assert 1-(F(23,16)*h)**2/2>L
    assert 2*L**2>F('1.5')
    assert F('1.18')-F('.2')-F('.854')>F('.125')
    assert F('1.18')-F('.2')-F('.717')<F('.264')
    assert sin(F('.125')-F('.002'))[0]>F('.12')
    assert F('.264')+F('.002')<F('.27')
    # f_ss - c f_s + 3 h^2 f = 0. Over |s-1|<=7/16, c<=16/7.
    assert 3*h*h*2*F(7,16)**2*3 < h/100
    assert F('.27')*F(3,4)+F('.01')<F('.25')
    assert F('.12')*F('.002')-h/100>F('.6')*h
    # The whole source sliver is within the readout and late cones.
    assert F(21,16)-F(33,32)>F(3,16)+F(1,16)
    assert F(21,16)-F(1,8)>F(3,16)+F(1,8)+F(1,16)
    assert F(22,16)+F(3,16)+F(1,8)<2
    # At the early side of the truncated comparison s'=43/32 the
    # lowest incoming label has v=xi_i-2h even at s=14/16.
    assert F(3,16)+2*F(43,32)-F(14,16)==2
    assert F(3,16)+F(23-14,16)==F(3,4)
    # All late target cones stay below v=xi_i and above xi_i-ell.
    assert F(1,8)>F(1,16) and F(3,16)+2*F(23,16)<8
    assert F('.1414')**2<F('.02')
    gap=F('.1414')*h**3*L**2*(F(14,16)**3-F(3,4)**3)/3
    assert gap>F('1.69e-13')
    assert F(31,32)*L>F('.95')
    assert (F(1,16)/4)/F(33,32)>F('.014')
    assert F(1,16)/(4*F(33,32))>F(1,128)
    # Late memory from the rectangular source alone.
    common=F(3,512)*L/8*F(2,3)/F('.27')
    p=common*F('.12')/F(22,16)**3
    d=common*F('.14')*ell*h/F(22,16)**2
    assert p>F('8.3e-5') and d>F('6.37e-11')
    assert p-px>F('6e-5') and d-dx>F('4e-11')
    print('late margins after offsets',float(p-px),float(d-dx))


def check(n=1024):
    assert n%32==0
    a=F(1,n)
    size=10**25
    def cut(x):
        return F((size*x)//1,size)
    def ramp(i):
        # 64 subsegments per rising or falling side for n=1024.
        def env(k):
            x=F(step(k,n//16),M)
            return max(F(0),x-F(2,M)),min(F(1),x+F(2,M))
        return env(min(i,3*n//16-i)),env(min(i-5*n//16,9*n//16-i))

    with (DATA/'pickup.csv').open() as f:
        rows=list(csv.DictReader(f))
    assert len(rows)==577
    worst=F(1)
    p=d=vy=vz=F(0)
    for j in range(9*n//16+1):
        t=F(23,16)-a*j
        (lo,hi),(gr,gh)=ramp(j)
        if n==1024:
            row=rows[j]
            assert int(row['j'])==j and F(row['s'])==t
            assert abs(F(row['write'])-lo)<F('2e-16')
            assert abs(F(row['read'])-gr)<F('2e-16')
            estimates=[p,d,p*L*t/F('.27'),d*L*t*h*ell/F('.27')]
            v,w=estimates[2:]
            estimates.extend([2*gr*v*w,2*gr*max(0,v-px)*max(0,w-dx)])
            for value,k in zip(estimates,'Pbar Dbar p d clear bias'.split()):
                assert abs(value-F(row[k]))<=F('1e-21')+abs(value)*F('2e-10'),(j,k,value,row[k])
        if F(31,32)<t<=F(33,32):
            # Uniform on the entire closed cell, not just at a node.
            assert gr>F('.9999999')
            v=(t-a)*L*p/F('.27')-px
            w=(t-a)*L*d*h*ell/F('.27')-dx
            assert min(v,w)>0
            worst=min(worst,2*v*w)
        if j==9*n//16:break
        (lo1,hi1),(_,gh1)=ramp(j+1)
        wl,wh,gh=min(lo,lo1),max(hi,hi1),max(gh,gh1)
        K=2*L*L-gh
        yy=(p*(K-wh/2)+F('.06')*wl/t)/t**2
        zz=(d*(K-3*wh/2)+(F('.07')*wl if t<=F(43,32) else 0))/t**2
        assert min(yy,zz)>=0
        p,d=cut(p+a*(vy+a*yy/2)),cut(d+a*(vz+a*zz/2))
        vy,vz=cut(vy+a*yy),cut(vz+a*zz)
    print(n,'cell minimum',float(worst))
    return worst


if __name__=='__main__':
    box()
    assert check(1024)>F('9.48e-12')
    assert check(512)>F('9.30e-12')
