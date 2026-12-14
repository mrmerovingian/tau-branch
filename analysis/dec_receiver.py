"""A finite radial baseline. Absolute errors refer to distance differences, not radii."""
from fractions import Fraction as R
from certify_dec import h,sqrt_lo,slab
from transit import save


def outward(x,lower=False):
    step=10**14
    v=(x*step)//1 if lower else -((-x*step)//1)
    return ('-' if v<0 else '')+str(abs(v)//step)+'.'+str(abs(v)%step).zfill(14)


def budget():
    limits=slab()
    scale=R(10**15)
    eps=R('3e-6')
    a=R('.036')
    g=h*a/sqrt_lo(1-h*a*a)
    assert g<R('.029')
    low,high=limits['signal_lower']*scale,limits['signal_upper']*scale
    assert low>R('5.9') and high<8
    # Total error here includes finite width plus the joint instrument error.
    eta=R('2.32')
    for width in map(R,('2e-3','2e-5','2e-7','2e-8','2e-9','2e-10')):
        width_error=R('.029')*eps*width*scale/(1-eps)
        transit=(1+eps)*width/sqrt_lo(1-h*a*a)
        assert eta+transit<R('2.35')
        # With an error <= 0.35e-15 times the true length on each difference.
        single=R('.35')
        op_error=2*single/(1-single/scale)
        err=op_error+width_error
        zero=R('5.9')*R('.8')-err
        one=8*R('.2')+err
        if width<=R('2e-9'):
            assert err<1 and zero>3>one
        yield dict(width=outward(width),delay_upper=outward(transit),bias_upper=outward(width_error),
                   total_upper=outward(err),zero_lower=outward(zero,True),one_upper=outward(one),
                   threshold_separates=int(zero>3>one))


if __name__=='__main__':
    data=list(budget())
    save('dec-receiver.csv',data)
    print(data[-2])
